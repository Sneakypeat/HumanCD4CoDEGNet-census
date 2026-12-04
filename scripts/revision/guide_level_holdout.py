#!/usr/bin/env python3
"""B4: guide-level holdout across the census (R2.2 guide level, R3.2).

The submission's guide-level panel (Figure 1h, data/holdout/holdout_guide_results.json)
discovered edges inside one guide's own fit, requiring adjusted p < 0.10 in both states within
that guide, and tested their signs in the other guide. Each guide carries about half of a
perturbation's cells, so very few reversals clear that bar: 14 instances, 8 unique edges, 4
regulators. The script that produced that panel is not in the repository or in the cluster
project folders (searched 24 Nov 2026), so part 0 below re-derives its edge set and asserts that
it reproduces the published edge table exactly before anything new is computed. Matching that
table shows the published rule required adjusted p < 0.10 in both states in BOTH guides' fits
(discovery and test guide alike), which is why so few reversals entered it.

Input: guide_level_extract.npz, built on the cluster by guide_level_extract.py from
GWCD4i.DE_stats.by_guide.h5mu: for each of the 618 eligible regulators, the Rest and Stim48hr
rows of log_fc, lfcSE, p_value and adj_p_value, fitted separately on guide 1 and guide 2 cells.

Part 0  reproduce the published panel (adj p < 0.10 in both states inside the training guide).
Part 1  census-anchored: every census edge (83,489 trans, 4,379 reversals) whose regulator has
        both guides fitted in both states. Does each guide, on its own cells, show both endpoint
        signs of the census edge? Reversals are compared with stable edges matched within
        regulator on weaker-endpoint magnitude and its standard error (the A4 matcher, reused),
        and with a background rate: how often a random edge of the same regulator shows that
        sign pattern in that guide. The census pools both guides' cells, so per-guide agreement
        is not independent of discovery; the matched stable arm carries the same selection, so
        the contrast between arms is the fair comparison. The guide-vs-guide agreement on the
        interaction contrast (stim minus rest) is reported as the threshold-free check.
Part 2  independent cells: discovery inside guide A at three thresholds (the published adjusted
        p < 0.10, and nominal p < 0.01 and < 0.05 in both states), validation of both signs in
        guide B, both directions. No census membership is used, so discovery and validation
        never share a cell.

All intervals are regulator-clustered bootstraps (edges of one regulator share its cells and
its knockdown).

Matching scale (A04, audit 3 Dec 2026). The A4 matcher applies its 0.25 caliper per axis and is
documented to work on axes standardised over the matching population; the Arce matching
(arce_matched_recurrence.py) and the donor-pair matching (holdout_attrition.py) z-score before
calling it. Until 4 Dec 2026 this script passed the raw natural-log axes, so its caliper was 0.25
log units, not 0.25 SD. Both call sites now standardise first: part 1 over every census edge
evaluable in both guides (strata are cut from it without re-standardising, as A4 does), part 2
over all discovery instances of a threshold, both folds pooled (as holdout_attrition.py). The
SD uses ddof=0, as A4.

Writes data/revision/guide_level_holdout_sdcaliper.json and
data/revision/guide_level_holdout_sdcaliper_census_edges.csv.gz.
--legacy-unstandardised-caliper reproduces the pre-A04 run and its original outputs,
data/revision/guide_level_holdout.json and guide_level_holdout_census_edges.csv.gz.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT / "scripts"), str(ROOT / "scripts/analysis")]
sys.path.insert(0, str(ROOT / "scripts/revision"))
from arce_matched_recurrence import CALIPER_SD, cluster_boot, match2d  # noqa: E402  reused, not reimplemented

EXTRACT = ROOT / "data/revision/guide_level_extract.npz"
CENSUS = ROOT / "data/census/census_master_edges.csv.gz"
PUBLISHED = ROOT / "data/holdout/holdout_guide_results.json"
PUB_EDGES = ROOT / "data/holdout/holdout_guide_edges.csv.gz"
OUT = ROOT / "data/revision/guide_level_holdout_sdcaliper.json"
OUT_EDGES = ROOT / "data/revision/guide_level_holdout_sdcaliper_census_edges.csv.gz"
LEGACY_OUT = ROOT / "data/revision/guide_level_holdout.json"
LEGACY_OUT_EDGES = ROOT / "data/revision/guide_level_holdout_census_edges.csv.gz"
RAW_AXES = ("log_minmag", "log_se_weak")          # natural log; pre-A04 matching ran on these
Z_AXES = ("z_log_minmag", "z_log_se_weak")
GUIDES = ("guide_1", "guide_2")
STATES = ("Rest", "Stim48hr")
N_BOOT = 2000
MAG_STRATA = (0.0, 0.25, 0.5, 1.0)


def load_extract() -> dict:
    z = np.load(EXTRACT, allow_pickle=False)
    G = {}
    for g in GUIDES:
        obs = pd.DataFrame(json.loads(str(z[f"{g}__obs_json"])))
        var = pd.Index(z[f"{g}__var"].astype(str))
        assert var.is_unique
        mats = {L: z[f"{g}__{L}"] for L in ("log_fc", "lfcSE", "p_value", "adj_p_value")}
        assert all(m.shape == (len(obs), len(var)) for m in mats.values())
        # regulator -> row per state, only regulators fitted in both states for this guide
        rows = {}
        for (reg, st), d in obs.groupby(["target_contrast", "culture_condition"]):
            assert len(d) == 1, (g, reg, st)
            rows.setdefault(reg, {})[st] = int(d.index[0])
        rows = {r: v for r, v in rows.items() if set(v) == set(STATES)}
        G[g] = {"obs": obs, "var": var, "rows": rows, **mats}
    assert G["guide_1"]["var"].equals(G["guide_2"]["var"])
    return G


def sgn(x: np.ndarray) -> np.ndarray:
    return np.sign(x).astype(int)


def standardise_axes(df: pd.DataFrame) -> tuple[pd.DataFrame, dict]:
    """Add z-scored copies of the two matching axes, over the rows where both are finite.

    Rows with a non-finite axis get NaN z and cannot be matched. A zero or undefined SD fails
    loudly instead of silently disabling the caliper.
    """
    out = df.copy()
    fin = np.isfinite(out[list(RAW_AXES)].astype(float)).all(axis=1).to_numpy()
    info = {"n_rows": int(len(out)), "n_rows_standardised": int(fin.sum()), "ddof": 0}
    for raw, z in zip(RAW_AXES, Z_AXES):
        v = out[raw].astype(float).to_numpy()
        mu, sd = float(v[fin].mean()), float(v[fin].std(ddof=0))
        if not (np.isfinite(sd) and sd > 0):
            raise ValueError(f"cannot standardise {raw}: sd={sd} over {int(fin.sum())} rows")
        out[z] = np.where(fin, (v - mu) / sd, np.nan)
        info[raw] = {"mean": mu, "sd": sd, "caliper_in_log_units": CALIPER_SD * sd}
    return out, info


def matched(df: pd.DataFrame, legacy: bool, reg_col: str = "regulator") -> pd.DataFrame:
    """The A4 matcher on standardised axes (0.25 SD), or on raw log axes if legacy (0.25 log units)."""
    return match2d(df, cols=RAW_AXES if legacy else Z_AXES, reg_col=reg_col)


# ---------------------------------------------------------------- part 0
def part0_reproduce(G: dict) -> dict:
    var = G["guide_1"]["var"]
    rows = []
    for tr, te in (("guide_1", "guide_2"), ("guide_2", "guide_1")):
        A, B = G[tr], G[te]
        for reg in sorted(set(A["rows"]) & set(B["rows"])):
            ra, rb = A["rows"][reg], B["rows"][reg]
            # the published rule, recovered by matching its edge table exactly: adjusted p < 0.10
            # in both states in BOTH guides' fits; only the signs are then compared
            sig = np.ones(len(var), bool)
            for st in STATES:
                sig &= (A["adj_p_value"][ra[st]] < 0.10) & (B["adj_p_value"][rb[st]] < 0.10)
            sig &= var != reg                                      # trans edges only
            fin = np.isfinite(B["log_fc"][rb["Rest"]]) & np.isfinite(B["log_fc"][rb["Stim48hr"]])
            for j in np.flatnonzero(sig & fin):
                aR, aS = A["log_fc"][ra["Rest"], j], A["log_fc"][ra["Stim48hr"], j]
                bR, bS = B["log_fc"][rb["Rest"], j], B["log_fc"][rb["Stim48hr"], j]
                rows.append({"regulator_id": reg, "target_id": var[j], "fold": f"{tr}->{te}",
                             "kind": "rev" if np.sign(aR) != np.sign(aS) else "stable",
                             "repro": int(np.sign(aR) == np.sign(bR) and np.sign(aS) == np.sign(bS))})
    P = pd.DataFrame(rows)
    pub = json.loads(PUBLISHED.read_text())
    pe = pd.read_csv(PUB_EDGES)
    k_ours = set(zip(P.regulator_id, P.target_id, P.fold))
    k_pub = set(zip(pe.regulator_id, pe.target_id, pe.fold))
    res = {"n_rows": int(len(P)), "n_rev_instances": int((P.kind == "rev").sum()),
           "n_unique_rev_edges": int(P[P.kind == "rev"][["regulator_id", "target_id"]]
                                     .drop_duplicates().shape[0]),
           "rev_repro_instance": float(P[P.kind == "rev"].repro.mean()),
           "stable_repro": float(P[P.kind == "stable"].repro.mean()),
           "edge_set_identical_to_published": k_ours == k_pub,
           "n_only_ours": len(k_ours - k_pub), "n_only_published": len(k_pub - k_ours)}
    assert res["n_rows"] == pub["edge_table"]["n_rows"] == 5006, res
    assert res["n_rev_instances"] == pub["n_rev_instances"] == 14, res
    assert res["n_unique_rev_edges"] == pub["n_unique_rev_edges"] == 8, res
    assert abs(res["rev_repro_instance"] - pub["by_threshold"][">0"]["rev_repro_instance"]) < 1e-3
    assert res["edge_set_identical_to_published"], res
    return res


# ---------------------------------------------------------------- part 1
def census_frame(G: dict) -> pd.DataFrame:
    E = pd.read_csv(CENSUS, usecols=["regulator", "regulator_ensg", "target", "target_ensg",
                                     "is_self", "lfc_Rest", "se_Rest", "lfc_Stim48",
                                     "se_Stim48", "kind"])
    E = E[~E.is_self.astype(bool)].reset_index(drop=True)
    assert len(E) == 83489 and int((E.kind == "rev").sum()) == 4379
    assert set(E.kind) == {"rev", "stable"}
    var = G["guide_1"]["var"]
    col = pd.Series(np.arange(len(var)), index=var)
    E["j"] = E.target_ensg.map(col)
    for g in GUIDES:
        rows = G[g]["rows"]
        rR = E.regulator_ensg.map({r: v["Rest"] for r, v in rows.items()})
        rS = E.regulator_ensg.map({r: v["Stim48hr"] for r, v in rows.items()})
        ok = rR.notna() & rS.notna() & E.j.notna()
        for st, rr in (("Rest", rR), ("Stim48hr", rS)):
            for L, nm in (("log_fc", "lfc"), ("lfcSE", "se"), ("p_value", "p")):
                v = np.full(len(E), np.nan)
                v[ok.to_numpy()] = G[g][L][rr[ok].astype(int).to_numpy(), E.j[ok].astype(int).to_numpy()]
                E[f"{g}_{nm}_{st}"] = v
    E["rest_is_weaker"] = E.lfc_Rest.abs() <= E.lfc_Stim48.abs()
    E["minmag"] = np.minimum(E.lfc_Rest.abs(), E.lfc_Stim48.abs())
    E["se_weak"] = np.where(E.rest_is_weaker, E.se_Rest, E.se_Stim48)
    E["log_minmag"] = np.log(E.minmag)
    E["log_se_weak"] = np.log(E.se_weak)
    for g in GUIDES:
        fin = E[[f"{g}_lfc_Rest", f"{g}_lfc_Stim48hr"]].notna().all(axis=1)
        E[f"{g}_avail"] = fin
        E[f"{g}_repro"] = (np.sign(E[f"{g}_lfc_Rest"]) == np.sign(E.lfc_Rest)) & \
                          (np.sign(E[f"{g}_lfc_Stim48hr"]) == np.sign(E.lfc_Stim48)) & fin
    E["both_avail"] = E.guide_1_avail & E.guide_2_avail
    E["repro_both"] = E.guide_1_repro & E.guide_2_repro
    E["repro_mean"] = (E.guide_1_repro.astype(float) + E.guide_2_repro.astype(float)) / 2
    return E


def background_rate(E: pd.DataFrame) -> pd.Series:
    """Per edge: share of the SAME regulator's evaluable census edges whose per-guide signs show
    this edge's census sign pattern, averaged over the two guides. This is what reproduction
    would look like if the guide carried the regulator's typical pattern but no edge-specific
    information."""
    out = pd.Series(np.nan, index=E.index)
    for _, d in E.groupby("regulator"):
        acc = np.zeros(len(d))
        for g in GUIDES:
            pr, ps = np.sign(d[f"{g}_lfc_Rest"]), np.sign(d[f"{g}_lfc_Stim48hr"])
            pats = pd.Series(list(zip(pr, ps))).value_counts(normalize=True)
            want = list(zip(np.sign(d.lfc_Rest), np.sign(d.lfc_Stim48)))
            acc += np.array([pats.get(w, 0.0) for w in want])
        out.loc[d.index] = acc / 2
    return out


def rate_ci(d: pd.DataFrame, col: str) -> dict:
    v = float(d[col].mean())
    b = cluster_boot(d, lambda x: x[col].mean(), n_boot=N_BOOT, seed=1)
    return {"rate": v, "ci95": [float(np.percentile(b, 2.5)), float(np.percentile(b, 97.5))]}


def diff_ci(d: pd.DataFrame, col: str) -> dict:
    def f(x):
        r, s = x[x.kind == "rev"][col], x[x.kind == "stable"][col]
        return r.mean() - s.mean() if len(r) and len(s) else np.nan
    b = cluster_boot(d, f, n_boot=N_BOOT, seed=2)
    return {"diff": float(f(d)), "ci95": [float(np.percentile(b, 2.5)), float(np.percentile(b, 97.5))]}


def part1_census(E: pd.DataFrame, legacy: bool = False, out_edges: Path | None = None) -> dict:
    A = E[E.both_avail].copy()
    A["bg"] = background_rate(A)
    res = {"n_census_edges": int(len(E)), "n_evaluable_both_guides": int(len(A)),
           "n_rev_evaluable": int((A.kind == "rev").sum()),
           "n_rev_regulators": int(A[A.kind == "rev"].regulator.nunique()),
           "n_rev_not_evaluable": int(((E.kind == "rev") & ~E.both_avail).sum()),
           "noise_baseline_per_guide": 0.25, "noise_baseline_both_guides": 0.0625,
           "strata": {}}
    if not legacy:      # A04: standardise once over the evaluable set; strata reuse it, as A4
        A, res["standardisation"] = standardise_axes(A)
    for lo in MAG_STRATA:
        S = A[A.minmag > lo]
        rev = S[S.kind == "rev"]
        M = matched(S, legacy)                           # within regulator, magnitude AND SE
        Mr, Ms = M[M.kind == "rev"], M[M.kind == "stable"]
        st = {"n_rev": int(len(rev)), "n_rev_regulators": int(rev.regulator.nunique()),
              "n_matched_pairs": int(len(Mr))}
        if len(rev) == 0:
            res["strata"][f">{lo}"] = st
            continue
        for col in ("repro_mean", "repro_both"):
            st[col] = {"rev": rate_ci(rev, col),
                       "rev_matched": rate_ci(Mr, col) if len(Mr) else None,
                       "stable_matched": rate_ci(Ms, col) if len(Ms) else None,
                       "rev_minus_matched_stable": diff_ci(M, col) if len(Mr) else None,
                       "stable_all": float(S[S.kind == "stable"][col].mean())}
        st["background_rate_rev"] = float(rev.bg.mean())
        # threshold-free: do the two guides agree on the interaction contrast?
        d1 = rev.guide_1_lfc_Stim48hr - rev.guide_1_lfc_Rest
        d2 = rev.guide_2_lfc_Stim48hr - rev.guide_2_lfc_Rest
        rho = stats.spearmanr(d1, d2)
        st["guide1_vs_guide2_delta_spearman_rev"] = {"rho": float(rho.statistic), "p": float(rho.pvalue)}
        st["guides_agree_on_delta_sign_rev"] = float((np.sign(d1) == np.sign(d2)).mean())
        # where the reversals that fail in at least one guide concentrate
        fail = rev[~rev.repro_both]
        st["fail_both_guides_n"] = int(len(fail))
        st["fail_top_regulators"] = {k: int(v) for k, v in fail.regulator.value_counts().head(8).items()}
        st["fail_share_top5_regulators"] = float(fail.regulator.value_counts().head(5).sum() / len(fail)) \
            if len(fail) else None
        res["strata"][f">{lo}"] = st
    if out_edges is None:
        out_edges = LEGACY_OUT_EDGES if legacy else OUT_EDGES
    A.drop(columns=["bg"] + [c for c in Z_AXES if c in A]).to_csv(out_edges, index=False)
    return res


# ---------------------------------------------------------------- part 2
def part2_independent(G: dict, legacy: bool = False) -> dict:
    var = G["guide_1"]["var"]
    out = {}
    for name, layer, thr in (("adj_p<0.10", "adj_p_value", 0.10),
                             ("p<0.01", "p_value", 0.01), ("p<0.05", "p_value", 0.05)):
        rows = []
        for tr, te in (("guide_1", "guide_2"), ("guide_2", "guide_1")):
            A, B = G[tr], G[te]
            for reg in sorted(set(A["rows"]) & set(B["rows"])):
                ra, rb = A["rows"][reg], B["rows"][reg]
                sig = (A[layer][ra["Rest"]] < thr) & (A[layer][ra["Stim48hr"]] < thr) & (var != reg)
                fin = np.isfinite(B["log_fc"][rb["Rest"]]) & np.isfinite(B["log_fc"][rb["Stim48hr"]])
                j = np.flatnonzero(sig & fin)
                aR, aS = A["log_fc"][ra["Rest"], j], A["log_fc"][ra["Stim48hr"], j]
                bR, bS = B["log_fc"][rb["Rest"], j], B["log_fc"][rb["Stim48hr"], j]
                rev = np.sign(aR) != np.sign(aS)
                rep = (np.sign(aR) == np.sign(bR)) & (np.sign(aS) == np.sign(bS))
                # background: share of this regulator's discovered edges whose test-guide sign
                # pattern equals this edge's training pattern
                pat_te = pd.Series(list(zip(np.sign(bR), np.sign(bS)))).value_counts(normalize=True)
                bg = np.array([pat_te.get(p, 0.0) for p in zip(np.sign(aR), np.sign(aS))])
                seR, seS = A["lfcSE"][ra["Rest"], j], A["lfcSE"][ra["Stim48hr"], j]
                rows.append(pd.DataFrame({"regulator": reg, "target": var[j], "fold": f"{tr}->{te}",
                                          "kind": np.where(rev, "rev", "stable"), "repro": rep.astype(float),
                                          "bg": bg, "minmag": np.minimum(np.abs(aR), np.abs(aS)),
                                          "se_weak": np.where(np.abs(aR) <= np.abs(aS), seR, seS)}))
        P = pd.concat(rows, ignore_index=True)
        P["log_minmag"], P["log_se_weak"] = np.log(P.minmag), np.log(P.se_weak)
        P["reg_fold"] = P.regulator + "|" + P.fold         # match within regulator AND direction
        rv, sb = P[P.kind == "rev"], P[P.kind == "stable"]
        res = {"n_instances": int(len(P)), "n_rev_instances": int(len(rv)),
               "n_unique_rev_edges": int(rv[["regulator", "target"]].drop_duplicates().shape[0]),
               "n_rev_regulators": int(rv.regulator.nunique()),
               "n_stable_instances": int(len(sb))}
        if len(rv):
            res["rev_repro"] = rate_ci(rv, "repro")
            res["rev_background"] = float(rv.bg.mean())
            res["stable_repro"] = float(sb.repro.mean())
            # stable edges matched within regulator and fold on discovery magnitude and SE;
            # A04: standardised over all instances of this threshold, folds pooled
            if not legacy:
                P, res["standardisation"] = standardise_axes(P)
            M = matched(P, legacy, reg_col="reg_fold")
            Mr, Ms = M[M.kind == "rev"], M[M.kind == "stable"]
            res["matched"] = {"n_pairs": int(len(Mr)), "rev": float(Mr.repro.mean()),
                              "stable": float(Ms.repro.mean()),
                              "rev_minus_stable": diff_ci(M, "repro")}
            for lo in (0.25, 0.5):
                r2 = rv[rv.minmag > lo]
                res[f"rev_repro_minmag>{lo}"] = {"n": int(len(r2)),
                                                 "rate": float(r2.repro.mean()) if len(r2) else None}
        out[name] = res
    return out


def main(argv: list[str] | None = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--legacy-unstandardised-caliper", action="store_true",
                    help="pre-A04 behaviour: match on raw natural-log axes (0.25 log units)")
    ap.add_argument("--out", type=Path, help="override the JSON output path")
    ap.add_argument("--out-edges", type=Path, help="override the census-edge CSV output path")
    a = ap.parse_args(argv)
    legacy = a.legacy_unstandardised_caliper
    out = a.out or (LEGACY_OUT if legacy else OUT)
    out_edges = a.out_edges or (LEGACY_OUT_EDGES if legacy else OUT_EDGES)

    G = load_extract()
    res = {"_what": "B4 guide-level holdout across the census (R2.2, R3.2)",
           "n_regulators_both_states": {g: len(G[g]["rows"]) for g in GUIDES},
           "n_regulators_both_guides": len(set(G["guide_1"]["rows"]) & set(G["guide_2"]["rows"]))}
    if not legacy:
        res["matching"] = {
            "_A04": ("stable edges matched on axes standardised over the matching population; "
                     "caliper is 0.25 SD per axis, as documented for the A4 matcher. The pre-A04 "
                     "run (guide_level_holdout.json) used 0.25 natural-log units."),
            "axes": list(RAW_AXES), "caliper_sd_per_axis": CALIPER_SD,
            "standardised_over": {
                "part1": "census edges evaluable in both guides; strata reuse the z values",
                "part2": "all discovery instances of the threshold, both folds pooled"}}
    res["part0_reproduce_published"] = part0_reproduce(G)
    E = census_frame(G)
    res["part1_census_anchored"] = part1_census(E, legacy=legacy, out_edges=out_edges)
    res["part2_independent_cells"] = part2_independent(G, legacy=legacy)
    out.write_text(json.dumps(res, indent=1, default=float))
    print(json.dumps(res, indent=1, default=float))


if __name__ == "__main__":
    main()
