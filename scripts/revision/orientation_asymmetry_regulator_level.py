#!/usr/bin/env python3
"""B5 of the CSBJ revision (Reviewer 3, major 6): is the 318/214 orientation asymmetry of the
high-magnitude core robust at the regulator level?

The 532 high-magnitude reversals (identity-safe trans reversals with min(|lfc_Rest|,
|lfc_Stim48|) > 0.5; PAPER_FACTS) split 318 lost on stimulation (positive at rest, negative at
48 h) and 214 gained. Across all 4,379 reversals the split is 2,298 / 2,081. The reviewer asks
whether the high-magnitude excess survives once edges sharing a regulator are not treated as
independent, i.e. whether it reflects many regulators or a few prolific ones.

Tests, all on the 532 unless stated:
  1. edge-level binomial (the naive count, for reference only);
  2. regulator-clustered bootstrap interval on the pooled lost share (and target-clustered);
  3. GEE logistic intercept, exchangeable working correlation, clusters = regulator (robust SE);
  4. one vote per regulator: regulators whose high-magnitude reversals are mostly lost versus
     mostly gained, binomial sign test (ties dropped), at >= 1 and >= 3 core reversals;
     and the unweighted mean of per-regulator lost shares with a bootstrap interval;
  5. influence: the pooled share after removing the 1, 3 and 5 regulators contributing most;
  6. the magnitude dependence itself, within regulators: lost ~ core membership over all 4,379
     reversals, by GEE with regulator clusters and by a Mantel-Haenszel odds ratio stratified on
     regulator; plus the lost share by magnitude band.

Reads   data/census/census_master_edges.csv.gz
Writes  data/revision/orientation_asymmetry_regulator_level.json
        data/revision/orientation_asymmetry_per_regulator.csv
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy.stats import binomtest
from statsmodels.stats.contingency_tables import StratifiedTable

ROOT = Path(__file__).resolve().parents[2]
CENSUS = ROOT / "data/census/census_master_edges.csv.gz"
REV = ROOT / "data/revision"
SEED = 20261124
B = 20_000


def cluster_boot_share(groups: np.ndarray, y: np.ndarray, rng, n_boot: int = B) -> np.ndarray:
    codes, uniq = pd.factorize(groups)
    G = len(uniq)
    num = np.bincount(codes, weights=y, minlength=G)
    den = np.bincount(codes, minlength=G).astype(float)
    w = rng.multinomial(G, np.full(G, 1.0 / G), size=n_boot).astype(float)
    return (w @ num) / (w @ den)


def gee_logit(y: np.ndarray, X: np.ndarray, groups: np.ndarray):
    codes, _ = pd.factorize(groups)
    order = np.argsort(codes, kind="stable")          # GEE expects clusters contiguous
    m = sm.GEE(y[order], X[order], groups=codes[order], family=sm.families.Binomial(),
               cov_struct=sm.cov_struct.Exchangeable())
    return m.fit()


def expit(v: float) -> float:
    return float(1 / (1 + np.exp(-v)))


def main() -> None:
    rng = np.random.default_rng(SEED)
    e = pd.read_csv(CENSUS, usecols=["regulator", "target", "is_self", "lfc_Rest", "lfc_Stim48",
                                     "kind", "direction"])
    e = e[~e.is_self.astype(bool)]
    assert len(e) == 83_489 and int((e.kind == "rev").sum()) == 4_379
    r = e[e.kind == "rev"].copy()
    lost_by_sign = (r.lfc_Rest > 0) & (r.lfc_Stim48 < 0)
    assert ((r.direction == "lost_on_activation") == lost_by_sign).all(), "direction label vs signs"
    r["lost"] = lost_by_sign.astype(int)
    r["minabs"] = np.minimum(r.lfc_Rest.abs(), r.lfc_Stim48.abs())
    r["core"] = (r.minabs > 0.5).astype(int)
    assert int(r.lost.sum()) == 2298 and len(r) - int(r.lost.sum()) == 2081
    c = r[r.core == 1]
    assert len(c) == 532 and int(c.lost.sum()) == 318, (len(c), int(c.lost.sum()))
    assert c.regulator.nunique() == 170 and c.target.nunique() == 382   # PAPER_FACTS

    out: dict = {"_what": "B5: 318/214 orientation asymmetry of the 532-edge core at regulator level",
                 "seed": SEED, "n_boot": B,
                 "core_rule": "kind == rev and min(|lfc_Rest|, |lfc_Stim48|) > 0.5",
                 "core": {"edges": 532, "lost": 318, "gained": 214, "regulators": 170,
                          "targets": 382, "lost_share": 318 / 532},
                 "all_reversals": {"edges": 4379, "lost": 2298, "lost_share": 2298 / 4379}}

    y = c.lost.to_numpy().astype(float)
    # 1. naive
    out["edge_binomial_p"] = float(binomtest(318, 532, 0.5).pvalue)
    # 2. cluster bootstraps
    br = cluster_boot_share(c.regulator.to_numpy(), y, rng)
    bt = cluster_boot_share(c.target.to_numpy(), y, rng)
    out["regulator_cluster_boot"] = {"lost_share_95": [float(np.percentile(br, 2.5)),
                                                       float(np.percentile(br, 97.5))],
                                     "share_le_0.5": float((br <= 0.5).mean())}
    out["target_cluster_boot"] = {"lost_share_95": [float(np.percentile(bt, 2.5)),
                                                    float(np.percentile(bt, 97.5))],
                                  "share_le_0.5": float((bt <= 0.5).mean())}
    # 3. GEE intercept
    g = gee_logit(y, np.ones((len(y), 1)), c.regulator.to_numpy())
    b0, se0 = float(g.params[0]), float(g.bse[0])
    out["gee_intercept"] = {"lost_share": expit(b0),
                            "lost_share_95": [expit(b0 - 1.96 * se0), expit(b0 + 1.96 * se0)],
                            "p_vs_half": float(g.pvalues[0]),
                            "working_correlation": float(g.cov_struct.dep_params)}
    # 4. one vote per regulator
    per = c.groupby("regulator").agg(core_n=("lost", "size"), core_lost=("lost", "sum"))
    per["core_lost_share"] = per.core_lost / per.core_n
    votes = {}
    for k in (1, 3):
        s = per[per.core_n >= k]
        maj_l = int((s.core_lost_share > 0.5).sum())
        maj_g = int((s.core_lost_share < 0.5).sum())
        votes[f"regulators_with_>={k}_core"] = {
            "regulators": int(len(s)), "mostly_lost": maj_l, "mostly_gained": maj_g,
            "tied": int(len(s) - maj_l - maj_g),
            "sign_test_p": float(binomtest(maj_l, maj_l + maj_g, 0.5).pvalue)}
    out["one_vote_per_regulator"] = votes
    sh = per.core_lost_share.to_numpy()
    bm = np.array([rng.choice(sh, len(sh)).mean() for _ in range(B)])
    out["unweighted_mean_regulator_lost_share"] = {
        "mean": float(sh.mean()), "boot_95": [float(np.percentile(bm, 2.5)),
                                              float(np.percentile(bm, 97.5))]}
    # 5. influence
    top = per.sort_values("core_n", ascending=False)
    infl = {}
    for k in (1, 3, 5):
        drop = set(top.index[:k])
        rest = c[~c.regulator.isin(drop)]
        infl[f"drop_top_{k}"] = {"dropped": sorted(drop), "edges_left": int(len(rest)),
                                 "lost_share": float(rest.lost.mean()),
                                 "binomial_p": float(binomtest(int(rest.lost.sum()), len(rest)).pvalue)}
    out["influence"] = infl
    out["top_contributors"] = top.head(10).reset_index().to_dict(orient="records")

    # 6. magnitude dependence within regulators, over all 4,379 reversals
    bands = [(0, 0.25), (0.25, 0.5), (0.5, 1.0), (1.0, np.inf)]
    out["lost_share_by_min_abs_lfc_band"] = {
        f"({lo},{hi}]": {"edges": int(((r.minabs > lo) & (r.minabs <= hi)).sum()),
                          "lost_share": float(r.lost[(r.minabs > lo) & (r.minabs <= hi)].mean())}
        for lo, hi in bands}
    X = sm.add_constant(r.core.to_numpy().astype(float))
    gm = gee_logit(r.lost.to_numpy().astype(float), X, r.regulator.to_numpy())
    b1, se1 = float(gm.params[1]), float(gm.bse[1])
    out["within_regulator_magnitude_gee"] = {"odds_ratio_core_vs_rest": float(np.exp(b1)),
                                             "or_95": [float(np.exp(b1 - 1.96 * se1)),
                                                       float(np.exp(b1 + 1.96 * se1))],
                                             "p": float(gm.pvalues[1])}
    tabs = []
    for _, d in r.groupby("regulator"):
        t = np.array([[((d.core == 1) & (d.lost == 1)).sum(), ((d.core == 1) & (d.lost == 0)).sum()],
                      [((d.core == 0) & (d.lost == 1)).sum(), ((d.core == 0) & (d.lost == 0)).sum()]])
        if t[0].sum() and t[1].sum() and t[:, 0].sum() and t[:, 1].sum():   # informative strata
            tabs.append(t)
    st = StratifiedTable(tabs)
    out["within_regulator_magnitude_mantel_haenszel"] = {
        "informative_regulators": len(tabs), "odds_ratio": float(st.oddsratio_pooled),
        "or_95": [float(v) for v in st.oddsratio_pooled_confint()],
        "p": float(st.test_null_odds().pvalue)}
    gs = sm.add_constant(np.log(r.minabs.to_numpy()))
    gc = gee_logit(r.lost.to_numpy().astype(float), gs, r.regulator.to_numpy())
    out["within_regulator_log_magnitude_gee"] = {"or_per_e_fold_min_abs_lfc": float(np.exp(gc.params[1])),
                                                 "p": float(gc.pvalues[1])}

    per.reset_index().to_csv(REV / "orientation_asymmetry_per_regulator.csv", index=False)
    (REV / "orientation_asymmetry_regulator_level.json").write_text(json.dumps(out, indent=1, default=str))
    print(json.dumps({k: v for k, v in out.items() if k != "top_contributors"}, indent=1, default=str))
    print(top.head(10))


if __name__ == "__main__":
    main()
