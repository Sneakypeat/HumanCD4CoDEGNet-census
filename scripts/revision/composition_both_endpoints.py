#!/usr/bin/env python3
"""Composition check at BOTH reversal endpoints (full R1 audit, finding A01).

Why this script exists
----------------------
``scripts/atlas/build_composition_edge_table.py`` (fig3-composition-v2.0.0) compares the
mean absolute composition component with the published effect at each edge's WEAKER
endpoint only. A composition change at the stronger endpoint is invisible to that rule.
The audit counterexample (submission/audits/2026-12-03/composition_counterexample.py)
has Rest total +0.20 (composition 0, within +0.20) and Stim48hr total -0.9155
(composition -1.1155, within +0.20): the reversal is produced entirely by composition at
the stronger endpoint, and the published rule returns "cannot flip". That script, its
tables and its published "0 of 4,102" are left untouched; this script adds the corrected
rule as a separate, reproducible analysis.

Quantities (one estimator scale throughout)
-------------------------------------------
``scripts/atlas/atlas_decompose.py`` stores, for every donor-guide unit u (one donor, one
condition, one guide) and target t, the exact Shapley split of the pooled-mean log2 ratio
against the same shard's non-targeting cells over K = 3 activation sub-states:

    T_u = log2(m_KO / m_NTC) = C_u + W_u

with C_u the between-sub-state (composition) component and W_u the within-sub-state
component. For edge (r, t) and endpoint c in {Rest, Stim48hr} we aggregate over EXACTLY the
units of the published estimator (units of regulator r in condition c with at least 10
knockdown cells in every sub-state, each unit weighted equally; a unit is dropped for a target
when its components are not finite, jointly for T, C and W):

    T_c = mean_u T_u,   C_c = mean_u C_u,   W_c = mean_u W_u = T_c - C_c     (signed)
    A_c = mean_u |C_u|                          (the published statistic, now at both endpoints)

The published DESeq2 coefficients b_c are used ONLY for (i) the reversal orientation
s_c = sign(b_c) and (ii) which endpoint is the weaker one (argmin_c |b_c|, ties to Rest, as
in ``bind_edges``). No decomposition component is ever subtracted from, or compared in
magnitude with, b_c.

Decision rule
-------------
Per endpoint c:

    reproduced_c      =  s_c * T_c > 0
                         (the decomposition total carries the published sign at c)
    comp_sets_sign_c  =  reproduced_c  and  s_c * W_c <= 0
                         (removing endpoint c's signed composition component leaves a
                         within-state component that is zero or of the opposite sign)

For a reversal (s_Rest = -s_Stim48hr) the edge is ASSESSABLE when both endpoints have finite
aggregates and reproduced_Rest and reproduced_Stim48hr. For an assessable reversal:

    composition_at_c       =  comp_sets_sign_c
        removing the composition component at c alone leaves (W_c, T_other), which no
        longer have opposite signs: the reversal disappears.
    composition_either     =  composition_at_Rest  or  composition_at_Stim48hr
                           =  NOT (s_Rest * W_Rest > 0  and  s_Stim * W_Stim > 0)

i.e. a reversal "could be produced by composition" if, at EITHER endpoint, removing that
endpoint's signed composition component removes the opposite-sign pattern; equivalently, if
the within-state components alone do not reverse in the published orientation. (Neither
endpoint is flagged exactly when both within components carry their published signs, which
is the statement that the within-state components alone reverse.) A within component of
exactly zero counts as composition-produced (conservative). Flags are reported for the weaker
and the stronger endpoint separately, and for either.

Edges whose aggregates are finite at both endpoints but whose decomposition total lacks the
published sign at one or both endpoints are NOT REPRODUCED: the decomposition has no reversal
to attribute. They are counted, never dropped, and are added to a conservative upper bound.
Edges without finite aggregates at both endpoints are NOT COVERED and are counted the same way.

Magnitude bound (sensitivity on the same scale): bound_c = reproduced_c and A_c >= s_c * T_c.
Because s_c * C_c <= |C_c| <= A_c, comp_sets_sign_c implies bound_c, so the bound is an
upper bound that, like the published statistic, cannot be lowered by guide-level cancellation.

For stable edges (s_Rest = s_Stim48hr), comp_sets_sign_c is the base rate at which the
composition component sets an endpoint's sign. Reversals are compared with stable edges of the
same regulator matched on both published endpoint magnitudes. The identical rule applied to
the random per-cell state decomposition (zero-information run) gives the noise floor.

Modes
-----
  extract   HPC only: reads the July all-guide Shapley bundles (one ~6.8 GB array at a time)
            and writes the per-edge, per-endpoint signed table.
  analyse   local: applies the rule to that table and writes
            data/revision/composition_both_endpoints.json

Validation: scripts/revision/test_composition_both_endpoints.py (run before real data).
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
ANALYSIS_VERSION = "composition-both-endpoints-v1.0.0"
CONDITIONS = ("Rest", "Stim48hr")
MIN_KO_SUBSTATE_CELLS = 10
ADDITIVITY_TOLERANCE = 1e-4
PUBLISHED_REPRODUCTION_TOLERANCE = 1e-6

# Frozen inputs (sha256). Same files as fig3-composition-v2.0.0 (atlas_edge_composition_manifest.json).
SCOPE_SHA = "5b7c0a46dfa14b5b597ad1210efecb0fedb3d9538a11f568c8e967135846ad8d"
REAL_ARRAYS_SHA = "5d73f04b94ff9b91a6429a060f30cffb86f96d5b8e2776966ae71bb4ac108b34"
REAL_UNITS_SHA = "b5150a297222c135069b9c85b153b0343381dfafe376c68e9e7772d9c6223cdc"
ZERO_ARRAYS_SHA = "2cc60d0e5c5e351ca9726ed0552b5c0318ab1bcb231742aba16a831866b3e7a9"
ZERO_UNITS_SHA = "a3ce376624b11c2f127f7a662185ca6f4ddb5a1511e9a97020f3448070d0e674"
PUBLISHED_ALL_EDGES_SHA = "4e6344c1da0a8a2dfdc5728c8e01ad621f58a9e32ac32e377213bf133e9fc0a3"
PUBLISHED_COMPLETE_SHA = "6c7920b60ca3052a92809c0af29370270269590642e5433886d2590b01ddda55"
BUILDER_SHA = "1c36c23516db21326a4cc77d4f7dd63af4cf63fde7c4395db92ee4acd0f308c3"


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(8 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def load_builder(path: Path):
    """Import the published builder so scope validation and unit loading are reused, not copied."""
    assert sha256(path) == BUILDER_SHA, f"{path} is not the published builder (sha256 mismatch)"
    spec = importlib.util.spec_from_file_location("build_composition_edge_table", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


# ---------------------------------------------------------------------------
# Decision rule
# ---------------------------------------------------------------------------
def endpoint_rule(b, T, W, A=None) -> dict[str, np.ndarray]:
    """Per-endpoint flags (see module docstring). Arrays broadcast; NaN means not covered."""
    b, T, W = (np.atleast_1d(np.asarray(x, dtype=float)) for x in (b, T, W))
    assert np.all(np.isfinite(b)) and np.all(b != 0), "published effects must be finite and non-zero"
    s = np.sign(b)
    covered = np.isfinite(T) & np.isfinite(W)
    with np.errstate(invalid="ignore"):
        reproduced = covered & (s * T > 0)
        comp_sets_sign = reproduced & (s * W <= 0)
        out = {"covered": covered, "reproduced": reproduced, "comp_sets_sign": comp_sets_sign}
        if A is not None:
            A = np.atleast_1d(np.asarray(A, dtype=float))
            out["bound"] = reproduced & np.isfinite(A) & (A >= s * T)
    return out


def classify(b_rest, b_stim, T_rest, T_stim, W_rest, W_stim,
             A_rest=None, A_stim=None) -> dict[str, np.ndarray]:
    """Apply the both-endpoint rule to edges. Works for reversals and stable edges alike.

    Returns boolean arrays. ``flag_*`` are only true for assessable edges (finite at both
    endpoints and decomposition totals carrying the published sign at both endpoints).
    ``weaker``/``stronger`` use the published magnitudes (ties to Rest, as bind_edges).
    """
    b_rest = np.atleast_1d(np.asarray(b_rest, dtype=float))
    b_stim = np.atleast_1d(np.asarray(b_stim, dtype=float))
    er = endpoint_rule(b_rest, T_rest, W_rest, A_rest)
    es = endpoint_rule(b_stim, T_stim, W_stim, A_stim)
    weaker_is_rest = np.abs(b_rest) <= np.abs(b_stim)
    covered_both = er["covered"] & es["covered"]
    assessable = covered_both & er["reproduced"] & es["reproduced"]
    out = {
        "is_reversal": np.sign(b_rest) != np.sign(b_stim),
        "weaker_is_rest": weaker_is_rest,
        "covered_both": covered_both,
        "assessable": assessable,
        "not_reproduced": covered_both & ~assessable,
        "reproduced_rest": er["reproduced"],
        "reproduced_stim": es["reproduced"],
    }
    rules = [("", "comp_sets_sign")] + ([("bound_", "bound")] if A_rest is not None else [])
    for prefix, key in rules:
        flag_rest = assessable & er[key]
        flag_stim = assessable & es[key]
        out[f"{prefix}flag_rest"] = flag_rest
        out[f"{prefix}flag_stim"] = flag_stim
        out[f"{prefix}flag_weaker"] = np.where(weaker_is_rest, flag_rest, flag_stim)
        out[f"{prefix}flag_stronger"] = np.where(weaker_is_rest, flag_stim, flag_rest)
        out[f"{prefix}flag_either"] = flag_rest | flag_stim
        out[f"{prefix}flag_both"] = flag_rest & flag_stim
    return out


# ---------------------------------------------------------------------------
# Aggregation of unit-level components (used by extract; tested against production)
# ---------------------------------------------------------------------------
def usable_units(units: pd.DataFrame, relevant: set[str], min_cells: int) -> pd.DataFrame:
    """Rows of the published estimator: relevant regulator and >= min_cells in every sub-state."""
    keep = (units["min_ko_substate_cells"].ge(min_cells)
            & units["perturbed_gene"].astype(str).isin(relevant)).to_numpy()
    selected = units.loc[keep, ["donor", "condition", "guide", "perturbed_gene"]].copy()
    selected["row"] = np.flatnonzero(keep)
    return selected.reset_index(drop=True)


def endpoint_profiles(selected: pd.DataFrame, T: np.ndarray, C: np.ndarray,
                      W: np.ndarray) -> tuple[dict, dict]:
    """Signed per-(regulator, condition) means over usable units; rows of T/C/W follow ``selected``.

    Returns (profiles, diagnostics). profiles[(regulator, condition)] = dict of float64 arrays
    T, C, W, A (= mean |C|) and n (finite units per target).
    """
    assert T.shape == C.shape == W.shape and T.shape[0] == len(selected)
    profiles, max_additivity, mask_disagreements = {}, 0.0, 0
    groups = selected.groupby(["condition", "perturbed_gene"], sort=True).indices
    for (condition, regulator), index in groups.items():
        t, c, w = (x[index].astype(np.float64) for x in (T, C, W))
        finite = np.isfinite(t) & np.isfinite(c) & np.isfinite(w)
        mask_disagreements += int((np.isfinite(c) != finite).sum())
        n = finite.sum(axis=0)
        present = n > 0

        def mean(values: np.ndarray) -> np.ndarray:
            total = np.where(finite, values, 0.0).sum(axis=0)
            result = np.full(values.shape[1], np.nan)
            result[present] = total[present] / n[present]
            return result

        profile = {"T": mean(t), "C": mean(c), "W": mean(w), "A": mean(np.abs(c)), "n": n}
        gap = np.abs(profile["T"] - profile["C"] - profile["W"])[present]
        max_additivity = max(max_additivity, float(gap.max()) if gap.size else 0.0)
        profiles[(str(regulator), str(condition))] = profile
    assert max_additivity < ADDITIVITY_TOLERANCE, f"aggregated additivity broke: {max_additivity:.3e}"
    assert mask_disagreements == 0, (
        f"{mask_disagreements} unit-target cells have finite composition but non-finite total or "
        "within; the signed and published masks would differ"
    )
    return profiles, {"n_profiles": len(profiles), "max_aggregated_additivity_error": max_additivity,
                      "finite_mask_disagreements": mask_disagreements}


def bind_endpoints(scope: pd.DataFrame, target_ids: list[str], profiles: dict,
                   prefix: str) -> pd.DataFrame:
    """Per-edge columns {prefix}_{T,C,W,A,n}_{condition} at BOTH endpoints."""
    position = pd.Series(np.arange(len(target_ids)), index=target_ids)
    cols = {f"{prefix}_{q}_{c}": np.full(len(scope), np.nan) for q in "TCWAn" for c in CONDITIONS}
    for regulator, index in scope.groupby("regulator_ensg", sort=False).indices.items():
        targets = position.loc[scope["target_ensg"].iloc[index].astype(str)].to_numpy()
        for condition in CONDITIONS:
            profile = profiles.get((str(regulator), condition))
            if profile is None:
                continue
            for q in "TCWAn":
                cols[f"{prefix}_{q}_{condition}"][index] = profile[q][targets]
    return pd.DataFrame(cols, index=scope.index)


def load_rows(npz_path: Path, rows: np.ndarray, names=("total", "composition", "within")) -> dict:
    """Load one full array at a time from the bundle and keep only ``rows`` (float32)."""
    out = {}
    with np.load(npz_path, allow_pickle=False) as bundle:
        target_ids = [str(v) for v in bundle["target_genes"]]
        for name in names:
            full = bundle[name]
            out[name] = np.ascontiguousarray(full[rows])
            del full
    return {"target_ids": target_ids, **out}


def build_edge_table(scope: pd.DataFrame, runs: dict, min_cells: int) -> tuple[pd.DataFrame, dict]:
    """runs[prefix] = (units DataFrame, npz path). Returns per-edge table and diagnostics."""
    relevant = set(scope["regulator_ensg"].astype(str))
    table = scope[["regulator", "regulator_ensg", "target", "target_ensg", "kind",
                   "lfc_Rest", "lfc_Stim48hr", "minmag"]].copy()
    table["binding"] = np.where(table["lfc_Rest"].abs() <= table["lfc_Stim48hr"].abs(),
                                "Rest", "Stim48hr")
    diagnostics, target_ids_seen = {}, None
    for prefix, (units, npz_path) in runs.items():
        selected = usable_units(units, relevant, min_cells)
        arrays = load_rows(npz_path, selected["row"].to_numpy())
        if target_ids_seen is None:
            target_ids_seen = arrays["target_ids"]
            assert set(target_ids_seen) == set(scope["target_ensg"].astype(str)), "target-ID set drift"
        assert arrays["target_ids"] == target_ids_seen, f"{prefix} target order differs"
        profiles, diag = endpoint_profiles(selected, arrays["total"], arrays["composition"],
                                           arrays["within"])
        del arrays
        table = pd.concat([table, bind_endpoints(scope, target_ids_seen, profiles, prefix)], axis=1)
        diagnostics[prefix] = {"n_units": int(len(units)), "n_usable_relevant_units": int(len(selected)),
                               **diag}
    return table, diagnostics


def check_published_reproduction(table: pd.DataFrame, published: pd.DataFrame) -> dict:
    """A at the binding endpoint must equal the published comp_real/comp_zi (plumbing check)."""
    merged = table.merge(published[["regulator_ensg", "target_ensg", "binding", "comp_real", "comp_zi"]],
                         on=["regulator_ensg", "target_ensg"], how="left", suffixes=("", "_pub"),
                         validate="one_to_one")
    assert merged["binding_pub"].eq(merged["binding"]).all(), "binding endpoint differs from published"
    report = {}
    for prefix, column in (("real", "comp_real"), ("zi", "comp_zi")):
        ours = np.where(merged["binding"].eq("Rest"), merged[f"{prefix}_A_Rest"],
                        merged[f"{prefix}_A_Stim48hr"])
        theirs = merged[column].to_numpy(dtype=float)
        assert (np.isfinite(ours) == np.isfinite(theirs)).all(), f"{column} coverage pattern differs"
        both = np.isfinite(ours)
        gap = float(np.max(np.abs(ours[both] - theirs[both]))) if both.any() else 0.0
        assert gap < PUBLISHED_REPRODUCTION_TOLERANCE, f"{column} not reproduced: max gap {gap:.3e}"
        report[column] = {"n_compared": int(both.sum()), "max_abs_difference": gap}
    return report


def run_extract(args: argparse.Namespace) -> None:
    for path, expected in ((args.scope, SCOPE_SHA), (args.real_arrays, REAL_ARRAYS_SHA),
                           (args.real_units, REAL_UNITS_SHA), (args.zeroinfo_arrays, ZERO_ARRAYS_SHA),
                           (args.zeroinfo_units, ZERO_UNITS_SHA),
                           (args.published_all_edges, PUBLISHED_ALL_EDGES_SHA)):
        assert sha256(path) == expected, f"{path} sha256 differs from the frozen July/August input"
    builder = load_builder(args.builder)
    scope = builder.load_scope(args.scope)               # asserts 83,415 edges / 4,377 reversals
    runs = {"real": (builder.load_units(args.real_units), args.real_arrays),
            "zi": (builder.load_units(args.zeroinfo_units), args.zeroinfo_arrays)}
    table, diagnostics = build_edge_table(scope, runs, args.min_substate_cells)
    reproduction = check_published_reproduction(table, pd.read_csv(args.published_all_edges))
    args.out_table.parent.mkdir(parents=True, exist_ok=True)
    table.to_csv(args.out_table, index=False,
                 compression={"method": "gzip", "compresslevel": 6, "mtime": 0})
    report = {
        "analysis_version": ANALYSIS_VERSION, "mode": "extract",
        "inputs_sha256": {"scope": SCOPE_SHA, "real_arrays": REAL_ARRAYS_SHA, "real_units": REAL_UNITS_SHA,
                          "zeroinfo_arrays": ZERO_ARRAYS_SHA, "zeroinfo_units": ZERO_UNITS_SHA,
                          "published_all_edges": PUBLISHED_ALL_EDGES_SHA, "builder": BUILDER_SHA},
        "script_sha256": sha256(Path(__file__)),
        "min_substate_cells": args.min_substate_cells,
        "aggregation": diagnostics,
        "published_binding_endpoint_reproduction": reproduction,
        "n_edges": int(len(table)),
        "out_table": {"name": args.out_table.name, "sha256": sha256(args.out_table)},
    }
    args.out_report.write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2))


# ---------------------------------------------------------------------------
# analyse (local)
# ---------------------------------------------------------------------------
def classify_frame(frame: pd.DataFrame, prefix: str) -> dict[str, np.ndarray]:
    return classify(frame["lfc_Rest"], frame["lfc_Stim48hr"],
                    frame[f"{prefix}_T_Rest"], frame[f"{prefix}_T_Stim48hr"],
                    frame[f"{prefix}_W_Rest"], frame[f"{prefix}_W_Stim48hr"],
                    frame[f"{prefix}_A_Rest"], frame[f"{prefix}_A_Stim48hr"])


def counts(flags: dict[str, np.ndarray], mask: np.ndarray | None = None) -> dict:
    mask = np.ones(len(flags["assessable"]), bool) if mask is None else np.asarray(mask, bool)
    n = lambda key: int((flags[key] & mask).sum())
    assessable = n("assessable")
    out = {"n": int(mask.sum()), "n_covered_both_endpoints": n("covered_both"),
           "n_not_covered_both_endpoints": int(mask.sum()) - n("covered_both"),
           "n_not_reproduced_by_decomposition": n("not_reproduced"), "n_assessable": assessable}
    for label, prefix in (("signed_rule", ""), ("magnitude_bound_rule", "bound_")):
        block = {where: n(f"{prefix}flag_{where}") for where in ("weaker", "stronger", "either", "both")}
        block["fraction_either_of_assessable"] = block["either"] / assessable if assessable else None
        block["conservative_upper_bound_either_plus_unassessable"] = block["either"] + (int(mask.sum()) - assessable)
        out[label] = block
    return out


def match_stable(frame: pd.DataFrame, rev_mask: np.ndarray, stable_mask: np.ndarray) -> np.ndarray:
    """For each reversal row, the index of the same-regulator stable row nearest on
    (log |b_weaker|, log |b_stronger|); with replacement; -1 when the regulator has none.
    Ties resolve to the first stable row in table order (deterministic)."""
    weak = np.log(np.minimum(frame["lfc_Rest"].abs(), frame["lfc_Stim48hr"].abs()).to_numpy())
    strong = np.log(np.maximum(frame["lfc_Rest"].abs(), frame["lfc_Stim48hr"].abs()).to_numpy())
    regulators = frame["regulator_ensg"].astype(str).to_numpy()
    matched = np.full(len(frame), -1)
    stable_index = np.flatnonzero(stable_mask)
    by_regulator = pd.Series(stable_index).groupby(regulators[stable_index]).apply(np.asarray).to_dict()
    for i in np.flatnonzero(rev_mask):
        pool = by_regulator.get(regulators[i])
        if pool is None or not len(pool):
            continue
        distance = (weak[pool] - weak[i]) ** 2 + (strong[pool] - strong[i]) ** 2
        matched[i] = pool[int(np.argmin(distance))]
    return matched


def repo_path(path: Path) -> str:
    try:
        return str(path.resolve().relative_to(ROOT))
    except ValueError:
        return path.name


def run_analyse(args: argparse.Namespace) -> None:
    extract_report = json.loads(args.extract_report.read_text())
    table_sha = sha256(args.table)
    assert table_sha == extract_report["out_table"]["sha256"], "edge table differs from the extract report"
    assert sha256(args.published_complete) == PUBLISHED_COMPLETE_SHA
    frame = pd.read_csv(args.table)
    published = pd.read_csv(args.published_complete)
    covered_keys = set(map(tuple, published.loc[published["kind"].eq("rev"),
                                                ["regulator_ensg", "target_ensg"]].to_numpy()))
    assert len(covered_keys) == 4102, len(covered_keys)
    keys = list(zip(frame["regulator_ensg"], frame["target_ensg"]))
    covered = np.array([k in covered_keys for k in keys])
    published_keys = set(map(tuple, published[["regulator_ensg", "target_ensg"]].to_numpy()))
    in_published = np.array([k in published_keys for k in keys])
    rev = frame["kind"].eq("rev").to_numpy()
    stable = frame["kind"].eq("stable").to_numpy()
    assert int((rev & covered).sum()) == 4102

    real = classify_frame(frame, "real")
    zero = classify_frame(frame, "zi")
    assert np.array_equal(real["is_reversal"], rev), "kind label disagrees with published signs"

    # Published (weaker-endpoint, mixed-scale) rule reproduced from the extracted A: must give 0.
    a_weak = np.where(real["weaker_is_rest"], frame["real_A_Rest"], frame["real_A_Stim48hr"])
    published_rule_hits = int(((a_weak > frame["minmag"].to_numpy()) & rev & covered).sum())

    reversal = counts(real, rev & covered)
    reversal["published_weaker_endpoint_rule_reproduced"] = {
        "n_mean_abs_composition_exceeds_weaker_published_endpoint": published_rule_hits}
    # weaker endpoint on the decomposition scale (|T|) versus published |b|
    t_weaker_is_rest = frame["real_T_Rest"].abs().to_numpy() <= frame["real_T_Stim48hr"].abs().to_numpy()
    reversal["n_assessable_where_decomposition_weaker_endpoint_differs"] = int(
        (real["assessable"] & rev & covered & (t_weaker_is_rest != real["weaker_is_rest"])).sum())
    nr = real["not_reproduced"] & rev & covered
    reversal["not_reproduced_breakdown"] = {
        "weaker_endpoint_only": int((nr & np.where(real["weaker_is_rest"], ~real["reproduced_rest"] & real["reproduced_stim"], ~real["reproduced_stim"] & real["reproduced_rest"])).sum()),
        "stronger_endpoint_only": int((nr & np.where(real["weaker_is_rest"], real["reproduced_rest"] & ~real["reproduced_stim"], real["reproduced_stim"] & ~real["reproduced_rest"])).sum()),
        "both_endpoints": int((nr & ~real["reproduced_rest"] & ~real["reproduced_stim"]).sum()),
    }

    # stable edges: all with paired published composition, and matched to assessable reversals
    stable_scope = stable & in_published
    stable_all = counts(real, stable_scope)
    rev_assess = rev & covered & real["assessable"]
    matched = match_stable(frame, rev_assess, stable_scope & real["assessable"])
    has_match = matched >= 0
    pair_rev = np.flatnonzero(rev_assess & has_match)
    pair_stable = matched[pair_rev]
    weak_gap = np.abs(np.log(frame["minmag"].to_numpy()[pair_rev]) - np.log(frame["minmag"].to_numpy()[pair_stable]))
    matched_block = {
        "matching": "same regulator; nearest on (log |weaker published effect|, log |stronger published "
                    "effect|); with replacement; among assessable stable edges",
        "n_assessable_reversals": int(rev_assess.sum()),
        "n_reversals_matched": int(len(pair_rev)),
        "n_distinct_stable_edges_used": int(len(np.unique(pair_stable))),
        "median_abs_log_ratio_weaker_endpoint": float(np.median(weak_gap)) if len(pair_rev) else None,
    }
    for where in ("weaker", "stronger", "either"):
        r = real[f"flag_{where}"][pair_rev]
        s = real[f"flag_{where}"][pair_stable]
        matched_block[where] = {"reversals_flagged": int(r.sum()), "matched_stable_flagged": int(s.sum()),
                                "both": int((r & s).sum()), "reversal_only": int((r & ~s).sum()),
                                "stable_only": int((~r & s).sum())}

    # top affected edges and regulators
    flagged = np.flatnonzero(real["flag_either"] & rev & covered)
    rows = []
    for i in flagged:
        rec = frame.iloc[i]
        endpoints = []
        for c, key in (("Rest", "flag_rest"), ("Stim48hr", "flag_stim")):
            if real[key][i]:
                s = np.sign(rec[f"lfc_{c}"])
                endpoints.append((c, float(s * rec[f"real_C_{c}"] / (s * rec[f"real_T_{c}"]))))
        worst = max(endpoints, key=lambda e: e[1])
        rows.append({"regulator": rec["regulator"], "target": rec["target"],
                     "regulator_ensg": rec["regulator_ensg"], "target_ensg": rec["target_ensg"],
                     "lfc_Rest": float(rec["lfc_Rest"]), "lfc_Stim48hr": float(rec["lfc_Stim48hr"]),
                     "weaker_endpoint": "Rest" if real["weaker_is_rest"][i] else "Stim48hr",
                     "flagged_endpoints": [e[0] for e in endpoints],
                     **{f"{q}_{c}": float(rec[f"real_{q}_{c}"]) for q in "TCWA" for c in CONDITIONS},
                     "max_composition_over_total": worst[1], "minmag": float(rec["minmag"])})
    # most consequential first: largest published weaker endpoint (the ratio explodes as T -> 0)
    rows.sort(key=lambda r: (-r["minmag"], r["regulator"], r["target"]))
    # |T_c| / |b_c| at flagged endpoints versus at every endpoint of assessable reversals: a flag
    # driven by a near-zero decomposition total is a different finding from one driven by composition
    ratio_rest = (frame["real_T_Rest"].abs() / frame["lfc_Rest"].abs()).to_numpy()
    ratio_stim = (frame["real_T_Stim48hr"].abs() / frame["lfc_Stim48hr"].abs()).to_numpy()
    base = rev & covered & real["assessable"]
    flagged_ratios = np.concatenate([ratio_rest[base & real["flag_rest"]], ratio_stim[base & real["flag_stim"]]])
    all_ratios = np.concatenate([ratio_rest[base], ratio_stim[base]])
    reversal["decomposition_total_over_published_effect"] = {
        "n_flagged_endpoints": int(len(flagged_ratios)),
        "median_at_flagged_endpoints": float(np.median(flagged_ratios)) if len(flagged_ratios) else None,
        "n_flagged_endpoints_below_0.25": int((flagged_ratios < 0.25).sum()),
        "median_at_all_assessable_reversal_endpoints": float(np.median(all_ratios)),
    }
    per_regulator = (pd.Series([r["regulator"] for r in rows]).value_counts()
                     if rows else pd.Series(dtype=int))
    rev_per_regulator = frame.loc[rev & covered, "regulator"].value_counts()

    result = {
        "_what": "A01: composition at BOTH reversal endpoints, signed Shapley components on one scale",
        "analysis_version": ANALYSIS_VERSION,
        "rule": {
            "per_endpoint": "s_c = sign(published b_c); reproduced_c = s_c*T_c > 0; flag_c = reproduced_c "
                            "and s_c*W_c <= 0 (removing endpoint c's signed composition leaves a within "
                            "component without the published sign)",
            "assessable": "finite aggregates at both endpoints and reproduced at both",
            "either": "flag_Rest or flag_Stim48hr = within-state components alone do not reverse in "
                      "the published orientation",
            "weaker_stronger": "by published |b_c|, ties to Rest (as bind_edges)",
            "magnitude_bound": "reproduced_c and mean_u|C_u| >= s_c*T_c; implied by the signed flag",
            "components": "T, C, W = equal-weight means over donor-guide units with >= 10 cells in every "
                          "sub-state (the published units); W = T - C; log2 pooled-mean ratios",
        },
        "provenance": {"edge_table": {"path": repo_path(args.table), "sha256": table_sha},
                       "extract_report": repo_path(args.extract_report),
                       "published_complete_table_sha256": PUBLISHED_COMPLETE_SHA,
                       "extract_script_sha256": extract_report["script_sha256"],
                       "analyse_script_sha256": sha256(Path(__file__)),
                       "test_script_sha256": sha256(Path(__file__).with_name("test_composition_both_endpoints.py")),
                       "published_binding_endpoint_reproduction":
                           extract_report["published_binding_endpoint_reproduction"]},
        "covered_reversals": reversal,
        "zero_information_control_reversals": counts(zero, rev & covered),
        "stable_edges_with_published_composition": stable_all,
        "matched_stable_comparison": matched_block,
        "regulators": {
            "n_regulators_with_flagged_reversal": int(len(per_regulator)),
            "top": [{"regulator": k, "flagged": int(v), "covered_reversals": int(rev_per_regulator[k])}
                    for k, v in per_regulator.head(15).items()],
        },
        "top_affected_edges": rows[: args.top],
        "n_flagged_edges_listed": min(len(rows), args.top),
    }
    args.out.write_text(json.dumps(result, indent=1) + "\n")
    print(json.dumps({k: result[k] for k in ("covered_reversals", "zero_information_control_reversals",
                                              "matched_stable_comparison")}, indent=1))


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = parser.add_subparsers(dest="mode", required=True)
    ex = sub.add_parser("extract")
    ex.add_argument("--scope", required=True, type=Path)
    ex.add_argument("--real-units", required=True, type=Path)
    ex.add_argument("--real-arrays", required=True, type=Path)
    ex.add_argument("--zeroinfo-units", required=True, type=Path)
    ex.add_argument("--zeroinfo-arrays", required=True, type=Path)
    ex.add_argument("--published-all-edges", required=True, type=Path)
    ex.add_argument("--builder", required=True, type=Path)
    ex.add_argument("--out-table", required=True, type=Path)
    ex.add_argument("--out-report", required=True, type=Path)
    ex.add_argument("--min-substate-cells", type=int, default=MIN_KO_SUBSTATE_CELLS)
    an = sub.add_parser("analyse")
    rev = ROOT / "data/revision"
    an.add_argument("--table", type=Path, default=rev / "composition_both_endpoints_edges.csv.gz")
    an.add_argument("--extract-report", type=Path, default=rev / "composition_both_endpoints_extract.json")
    an.add_argument("--published-complete", type=Path,
                    default=ROOT / "data/atlas/atlas_edge_composition_v2_identity_safe.csv.gz")
    an.add_argument("--out", type=Path, default=rev / "composition_both_endpoints.json")
    an.add_argument("--top", type=int, default=25)
    return parser.parse_args()


if __name__ == "__main__":
    arguments = parse_args()
    run_extract(arguments) if arguments.mode == "extract" else run_analyse(arguments)
