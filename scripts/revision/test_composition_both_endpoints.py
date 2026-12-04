#!/usr/bin/env python3
"""Positive and negative controls for composition_both_endpoints.py, run BEFORE real data.

Audit A01: the published weaker-endpoint rule misses a reversal produced by composition at the
stronger endpoint. These tests require the corrected rule to

  * return True on the audit counterexample, built with the production Shapley function, while
    the production weaker-endpoint rule (bind_edges) still returns False on it;
  * return False on a clean reversal with zero composition at both endpoints;
  * return True when composition drives the weaker endpoint;
  * behave correctly on further hand-built positive and negative controls (composition too small,
    composition opposing the observed sign, both endpoints flipped, a zero within component,
    decomposition not reproducing the published sign, a missing endpoint, stable edges);
  * satisfy its stated equivalence, mirror and scale invariances, and the bound ordering;
  * aggregate unit-level components exactly as the production estimator does (the absolute
    statistic must equal production ``aggregate_composition`` + ``bind_edges`` on synthetic bundles).

Run:  python3 scripts/run_memory_guarded.py --job-kind bounded-audit --estimated-peak-gib 1 \
          -- python3 scripts/revision/test_composition_both_endpoints.py
"""
from __future__ import annotations

import importlib.util
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))
import composition_both_endpoints as cbe  # noqa: E402


def load(path: Path, name: str):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


DECOMPOSE = load(ROOT / "scripts/atlas/atlas_decompose.py", "atlas_decompose")
BUILDER = load(ROOT / "scripts/atlas/build_composition_edge_table.py", "build_composition_edge_table")
SHAPLEY = DECOMPOSE.shapley_log_decomposition


def shapley_endpoint(f_ctrl, mu_ctrl, f_ko, within_log2):
    """Production Shapley split for one target when knockdown multiplies every sub-state mean by 2**within_log2."""
    f_ctrl, f_ko = np.asarray(f_ctrl, float), np.asarray(f_ko, float)
    mu_ctrl = np.asarray(mu_ctrl, float).reshape(-1, 1)
    total, comp, within = SHAPLEY(f_ctrl, mu_ctrl, f_ko, mu_ctrl * 2.0 ** within_log2)
    return float(total[0]), float(comp[0]), float(within[0])


def rule(b, T, C):
    """Classify one edge from published b, decomposition totals T and composition C (W = T - C)."""
    W = (T[0] - C[0], T[1] - C[1])
    A = (abs(C[0]), abs(C[1]))
    return {k: bool(v[0]) for k, v in cbe.classify(b[0], b[1], T[0], T[1], W[0], W[1], A[0], A[1]).items()}


# ---------------------------------------------------------------------------
# 1. Audit counterexample through the production functions
# ---------------------------------------------------------------------------
def test_audit_counterexample():
    control = np.full(3, 1 / 3)
    mu = [1.0, 3.0, 9.0]
    rest = shapley_endpoint(control, mu, control, 0.2)
    stim = shapley_endpoint(control, mu, [0.8, 0.1, 0.1], 0.2)
    assert np.isclose(rest[0], 0.2) and np.isclose(stim[0], -0.9154772174199358)
    assert rest[1] == 0.0 and np.isclose(stim[1], -1.1154772174199359)
    assert np.allclose([rest[2], stim[2]], [0.2, 0.2])
    # production weaker-endpoint rule (bind_edges, as in the audit) misses it
    scope = pd.DataFrame([{"regulator": "R", "regulator_ensg": "ENSG_R", "target": "T",
                           "target_ensg": "ENSG_T", "kind": "rev", "lfc_Rest": rest[0],
                           "lfc_Stim48hr": stim[0], "minmag": min(abs(rest[0]), abs(stim[0]))}])
    profiles = {("ENSG_R", "Rest"): np.abs([rest[1]]), ("ENSG_R", "Stim48hr"): np.abs([stim[1]])}
    bound = BUILDER.bind_edges(scope, ["ENSG_T"], profiles, profiles).iloc[0]
    assert bound["binding"] == "Rest" and not bound["comp_real"] > bound["minmag"]
    # corrected rule catches it, at the stronger endpoint only
    r = rule((rest[0], stim[0]), (rest[0], stim[0]), (rest[1], stim[1]))
    assert r["assessable"] and r["flag_either"] and r["flag_stronger"]
    assert not r["flag_weaker"] and not r["flag_both"] and r["weaker_is_rest"]
    assert r["bound_flag_either"] and r["bound_flag_stronger"]


# ---------------------------------------------------------------------------
# 2. Clean reversal, zero composition at both endpoints (production Shapley)
# ---------------------------------------------------------------------------
def test_clean_reversal_zero_composition():
    control = np.full(3, 1 / 3)
    rest = shapley_endpoint(control, [1, 3, 9], control, 0.3)
    stim = shapley_endpoint(control, [1, 3, 9], control, -0.5)
    assert rest[1] == 0.0 and stim[1] == 0.0
    r = rule((rest[0], stim[0]), (rest[0], stim[0]), (rest[1], stim[1]))
    assert r["assessable"] and not r["flag_either"] and not r["bound_flag_either"]


# ---------------------------------------------------------------------------
# 3. Composition drives the weaker endpoint (production Shapley)
# ---------------------------------------------------------------------------
def test_composition_drives_weaker_endpoint():
    control = np.full(3, 1 / 3)
    rest = shapley_endpoint(control, [1, 3, 9], [0.1, 0.1, 0.8], -0.1)   # shift up, within down
    stim = shapley_endpoint(control, [1, 3, 9], control, -1.0)
    assert rest[0] > 0 > stim[0] and abs(rest[0]) < abs(stim[0])
    assert rest[1] > rest[0] > 0 > rest[2]
    r = rule((rest[0], stim[0]), (rest[0], stim[0]), (rest[1], stim[1]))
    assert r["flag_either"] and r["flag_weaker"] and not r["flag_stronger"]


# ---------------------------------------------------------------------------
# 4. Further hand-built controls (published b equal to decomposition totals unless stated)
# ---------------------------------------------------------------------------
CONTROLS = [
    # name, b, T, C, expected {key: value}
    ("composition too small to flip", (0.3, -0.6), (0.3, -0.6), (0.1, -0.2),
     {"assessable": True, "flag_either": False, "bound_flag_either": False}),
    ("composition opposes the observed sign", (0.1, -0.6), (0.1, -0.6), (-0.2, 0.3),
     {"assessable": True, "flag_either": False, "bound_flag_either": True}),
    ("composition flips both endpoints", (0.2, -0.3), (0.2, -0.3), (0.3, -0.5),
     {"flag_either": True, "flag_both": True, "flag_weaker": True, "flag_stronger": True}),
    ("within component exactly zero at weaker endpoint", (0.2, -0.5), (0.2, -0.5), (0.2, 0.0),
     {"flag_either": True, "flag_weaker": True, "flag_stronger": False}),
    ("94% compositional at stronger endpoint but within still reverses", (0.2, -0.9), (0.2, -0.9),
     (0.0, -0.85), {"flag_either": False, "bound_flag_stronger": False}),
    ("negative-at-rest orientation, composition at stronger endpoint", (-0.2, 0.9), (-0.2, 0.9),
     (0.0, 1.1), {"flag_either": True, "flag_stronger": True, "flag_weaker": False}),
    ("stronger endpoint at Rest, composition there", (0.9, -0.2), (0.9, -0.2), (1.1, 0.0),
     {"weaker_is_rest": False, "flag_stronger": True, "flag_rest": True, "flag_weaker": False}),
    ("decomposition total lacks the published sign at the weaker endpoint", (0.2, -0.5),
     (-0.05, -0.5), (0.3, 0.0),
     {"assessable": False, "not_reproduced": True, "flag_either": False, "covered_both": True}),
    ("decomposition total is exactly zero", (0.2, -0.5), (0.0, -0.5), (0.0, 0.0),
     {"assessable": False, "not_reproduced": True}),
    ("stable edge, composition sets the stronger endpoint's sign", (0.2, 0.8), (0.2, 0.8), (0.0, 1.0),
     {"is_reversal": False, "flag_stronger": True, "flag_weaker": False}),
    ("stable edge, no composition", (0.2, 0.8), (0.2, 0.8), (0.0, 0.0),
     {"is_reversal": False, "flag_either": False}),
]


def test_hand_built_controls():
    for name, b, T, C, expected in CONTROLS:
        r = rule(b, T, C)
        for key, value in expected.items():
            assert r[key] == value, f"{name}: {key} = {r[key]}, expected {value}"


def test_missing_endpoint_is_not_covered():
    out = cbe.classify(0.2, -0.5, 0.2, np.nan, 0.2, np.nan, 0.0, np.nan)
    assert not out["covered_both"][0] and not out["assessable"][0] and not out["flag_either"][0]
    assert not out["not_reproduced"][0]


# ---------------------------------------------------------------------------
# 5. Properties on random reversals: equivalence, mirror, label swap, scale, bound ordering
# ---------------------------------------------------------------------------
def random_reversals(n=20_000, seed=7):
    rng = np.random.default_rng(seed)
    b_r = rng.choice([-1, 1], n) * rng.lognormal(-1.5, 0.7, n)
    b_s = -np.sign(b_r) * rng.lognormal(-1.5, 0.7, n)
    T_r = b_r + rng.normal(0, 0.1, n)
    T_s = b_s + rng.normal(0, 0.1, n)
    C_r = rng.normal(0, 0.15, n)
    C_s = rng.normal(0, 0.15, n)
    return b_r, b_s, T_r, T_s, C_r, C_s


def test_properties():
    b_r, b_s, T_r, T_s, C_r, C_s = random_reversals()
    W_r, W_s = T_r - C_r, T_s - C_s
    out = cbe.classify(b_r, b_s, T_r, T_s, W_r, W_s, np.abs(C_r), np.abs(C_s))
    a = out["assessable"]
    assert 0 < a.sum() < len(a) and 0 < out["flag_either"].sum() < a.sum()
    within_reverses = (np.sign(b_r) * W_r > 0) & (np.sign(b_s) * W_s > 0)
    assert np.array_equal(out["flag_either"][a], ~within_reverses[a]), "either != within-alone test"
    assert np.array_equal(out["flag_either"], out["flag_weaker"] | out["flag_stronger"])
    assert np.array_equal(out["flag_both"], out["flag_weaker"] & out["flag_stronger"])
    assert not (out["flag_either"] & ~a).any(), "a flag outside the assessable set"
    # bound is implied by the signed rule when A = |C| (and therefore when A = mean |C_u|)
    for where in ("weaker", "stronger", "either"):
        assert not (out[f"flag_{where}"] & ~out[f"bound_flag_{where}"]).any()
    # mirror: negate every signed quantity
    m = cbe.classify(-b_r, -b_s, -T_r, -T_s, -W_r, -W_s, np.abs(C_r), np.abs(C_s))
    # label swap: Rest <-> Stim48hr (no ties in continuous draws)
    s = cbe.classify(b_s, b_r, T_s, T_r, W_s, W_r, np.abs(C_s), np.abs(C_r))
    # scale by a positive constant
    k = cbe.classify(3 * b_r, 3 * b_s, 3 * T_r, 3 * T_s, 3 * W_r, 3 * W_s, 3 * np.abs(C_r), 3 * np.abs(C_s))
    for key in ("assessable", "flag_either", "flag_weaker", "flag_stronger", "bound_flag_either"):
        assert np.array_equal(out[key], m[key]), f"mirror changes {key}"
        assert np.array_equal(out[key], s[key]), f"label swap changes {key}"
        assert np.array_equal(out[key], k[key]), f"scaling changes {key}"
    assert np.array_equal(out["flag_rest"], s["flag_stim"])


def test_counts_block():
    b_r, b_s, T_r, T_s, C_r, C_s = random_reversals(2_000, seed=3)
    out = cbe.classify(b_r, b_s, T_r, T_s, T_r - C_r, T_s - C_s, np.abs(C_r), np.abs(C_s))
    c = cbe.counts(out)
    sr = c["signed_rule"]
    assert sr["either"] == sr["weaker"] + sr["stronger"] - sr["both"]
    assert c["n"] == c["n_assessable"] + c["n_not_reproduced_by_decomposition"] + c["n_not_covered_both_endpoints"]
    assert sr["conservative_upper_bound_either_plus_unassessable"] == sr["either"] + c["n"] - c["n_assessable"]


# ---------------------------------------------------------------------------
# 6. Unit aggregation reproduces the production estimator on synthetic bundles
# ---------------------------------------------------------------------------
def synthetic_bundle(directory: Path, seed: int):
    rng = np.random.default_rng(seed)
    regulators = [f"ENSGR{i:04d}" for i in range(5)] + ["ENSGXIRRELEVANT"]
    targets = [f"ENSGT{i:04d}" for i in range(30)]
    rows = []
    for regulator in regulators:
        for donor in ("D1", "D2", "D3", "D4"):
            for condition in cbe.CONDITIONS:
                for guide in ("g0", "g1"):
                    rows.append({"donor": donor, "condition": condition, "guide": f"{regulator}_{guide}",
                                 "perturbed_gene": regulator,
                                 "min_ko_substate_cells": int(rng.integers(0, 40))})
    units = pd.DataFrame(rows)
    # regulator 0 has no usable Stim48hr unit at all -> its Stim48hr endpoint must be missing
    units.loc[(units.perturbed_gene == regulators[0]) & (units.condition == "Stim48hr"),
              "min_ko_substate_cells"] = 3
    shape = (len(units), len(targets))
    composition = rng.normal(0, 0.2, shape).astype(np.float32)
    within = rng.normal(0, 0.4, shape).astype(np.float32)
    invalid = rng.random(shape) < 0.15
    composition[invalid] = np.nan
    within[invalid] = np.nan
    total = (composition.astype(np.float64) + within).astype(np.float32)
    npz = directory / f"bundle_{seed}.npz"
    np.savez_compressed(npz, total=total, composition=composition, within=within,
                        target_genes=np.array(targets))
    units_csv = directory / f"units_{seed}.csv.gz"
    units.to_csv(units_csv, index=False)
    scope_rows = []
    for regulator in regulators[:5]:
        for target in targets:
            b_r = rng.choice([-1, 1]) * rng.lognormal(-1.5, 0.5)
            b_s = (-1 if rng.random() < 0.3 else 1) * np.sign(b_r) * rng.lognormal(-1.5, 0.5)
            scope_rows.append({"regulator": regulator.lower(), "regulator_ensg": regulator, "target": target,
                               "target_ensg": target, "kind": "rev" if np.sign(b_r) != np.sign(b_s) else "stable",
                               "lfc_Rest": b_r, "lfc_Stim48hr": b_s, "minmag": min(abs(b_r), abs(b_s))})
    return pd.DataFrame(scope_rows), units, npz, units_csv, targets, (total, composition, within)


def test_aggregation_matches_production():
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        scope, units, npz, units_csv, targets, arrays = synthetic_bundle(tmp, seed=11)
        _, units_z, npz_z, units_csv_z, _, _ = synthetic_bundle(tmp, seed=12)
        relevant = set(scope["regulator_ensg"])
        real, _ = BUILDER.aggregate_composition(npz, units_csv, relevant, set(targets), 10)
        zero, _ = BUILDER.aggregate_composition(npz_z, units_csv_z, relevant, set(targets), 10)
        published = BUILDER.bind_edges(scope, targets, real, zero)
        table, diag = cbe.build_edge_table(scope, {"real": (BUILDER.load_units(units_csv), npz),
                                                   "zi": (BUILDER.load_units(units_csv_z), npz_z)}, 10)
        report = cbe.check_published_reproduction(table, published)
        assert report["comp_real"]["n_compared"] > 0 and report["comp_real"]["max_abs_difference"] < 1e-6
        assert diag["real"]["finite_mask_disagreements"] == 0
        # regulator 0 has no usable Stim48hr unit
        r0 = table["regulator_ensg"].eq("ENSGR0000")
        assert table.loc[r0, "real_T_Stim48hr"].isna().all() and table.loc[r0, "real_T_Rest"].notna().any()
        # signed means checked by hand for one regulator-condition-target
        total, composition, within = arrays
        reg, cond, target = "ENSGR0002", "Stim48hr", 7
        rows = units.index[(units.perturbed_gene == reg) & (units.condition == cond)
                           & (units.min_ko_substate_cells >= 10)]
        keep = rows[np.isfinite(composition[rows, target])]
        line = table.loc[table.regulator_ensg.eq(reg) & table.target_ensg.eq(targets[target])].iloc[0]
        if len(keep):
            assert np.isclose(line[f"real_T_{cond}"], total[keep, target].astype(float).mean(), atol=1e-7)
            assert np.isclose(line[f"real_C_{cond}"], composition[keep, target].astype(float).mean(), atol=1e-7)
            assert np.isclose(line[f"real_A_{cond}"], np.abs(composition[keep, target]).astype(float).mean(), atol=1e-7)
            assert line[f"real_n_{cond}"] == len(keep)
        assert np.allclose(table["real_T_Rest"] - table["real_C_Rest"], table["real_W_Rest"],
                           atol=1e-5, equal_nan=True)


def test_match_stable():
    frame = pd.DataFrame({
        "regulator_ensg": ["A", "A", "A", "B", "A"],
        "lfc_Rest": [0.2, 0.21, 0.9, 0.3, -0.5],
        "lfc_Stim48hr": [-0.8, 0.79, 0.95, -0.4, 0.6],
    })
    rev = np.array([True, False, False, True, True])
    stable = np.array([False, True, True, False, False])
    matched = cbe.match_stable(frame, rev, stable)
    # row 0 (0.2, 0.8) is nearest stable row 1 (0.21, 0.79); regulator B has no stable edge;
    # row 4 (0.5, 0.6) is nearer row 2 (0.9, 0.95; distance^2 0.557) than row 1 (0.828)
    assert matched[0] == 1 and matched[3] == -1 and matched[4] == 2
    assert matched[1] == -1 and matched[2] == -1


def main() -> None:
    tests = [(name, fn) for name, fn in globals().items() if name.startswith("test_") and callable(fn)]
    for name, fn in tests:
        fn()
        print(f"PASS {name}")
    print(f"ALL {len(tests)} TESTS PASSED")


if __name__ == "__main__":
    main()
