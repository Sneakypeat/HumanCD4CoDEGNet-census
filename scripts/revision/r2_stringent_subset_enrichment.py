#!/usr/bin/env python3
"""R2 Major 4: regulator enrichment (CCNC, SAGA) and target-level directional convergence in stricter subsets.

For each selection criterion the eligible edge set and the reversal labels are rebuilt, and both nulls
are refitted on that set (the reviewer's "null models and eligible interaction sets adapted to each
selection criterion"):

  full_census                 adjusted p < 0.10 in both states (the published census; reproduction check)
  padj_0.05, padj_0.01        census edges significant at the stricter per-state threshold in both states
  both_abs_lfc_gt_0.5         census edges with absolute log2 fold change > 0.5 at both endpoints
                              (stable and reversal edges alike; 532 reversals)
  mm_two_endpoint             reversals whose donor- and guide-aware mixed model fits opposite signs in the census
                              orientation, each endpoint with p < 0.05 (2,465), with all census stable edges as the
                              non-reversing comparison; stable edges were fitted only as matched controls, so this
                              filter applies to reversals only, and the text says so
  (A subset defined by the joint empirical-Bayes wrong-sign bound was removed on 9 Dec 2026: the author decided
  not to report that model, whose estimates depend on the null scale of the deposited z-statistics.)

Per subset:
  1. Degree-matched enrichment: each regulator against the other regulators of its out-degree decile
     (two-sided Fisher, BH), exactly as the published test, deciles recomputed on the subset.
  2. Target-aware null (target_aware_regulator_null.py): leave-one-regulator-out shrunk target propensity
     plus out-degree decile, refitted on the subset, 20,000 simulations. Effect sizes are observed /
     expected reversals with the 2.5-97.5% range of the simulated count; for CCNC, each SAGA subunit and
     the pooled SAGA and Mediator/CDK8 modules.
  3. Target-level single-orientation coherence (target_adjusted_coherence.py): observed share against the
     exact within-target null, with a target bootstrap interval.

Functions are imported from the two original scripts. On the full census the script must reproduce
their stored results exactly (same seed, same simulation draws) before any subset is analysed.

Writes data/revision/r2_stringent_subset_enrichment.json
       data/revision/r2_stringent_subset_per_regulator.csv
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy.stats import fisher_exact, norm
from statsmodels.stats.multitest import multipletests

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import target_adjusted_coherence as TC  # noqa: E402
import target_aware_regulator_null as TA  # noqa: E402

ROOT = HERE.parents[1]
REV = ROOT / "data/revision"
MM = REV / "interaction_mixed_model_edges.csv.gz"
OUT_JSON = REV / "r2_stringent_subset_enrichment.json"
OUT_CSV = REV / "r2_stringent_subset_per_regulator.csv"
SAGA = sorted(TA.COMPLEXES["SAGA HAT"])
FOCAL = ["CCNC"] + SAGA
MIN_REV = 30


def load() -> pd.DataFrame:
    e = pd.read_csv(TA.CENSUS)
    e = e[~e.is_self.astype(bool)].copy()
    assert len(e) == 83489 and int((e.kind == "rev").sum()) == 4379
    e["rev"] = (e.kind == "rev").astype(int)
    e["weaker"] = np.minimum(e.lfc_Rest.abs(), e.lfc_Stim48.abs())
    m = pd.read_csv(MM, usecols=["regulator", "target_ensg", "kind", "status", "rest", "rest_se", "stim", "stim_se"])
    m = m[(m.kind == "rev") & (m.status == "ok")]
    zc = norm.ppf(0.975)
    sup = ((np.sign(m.rest) != np.sign(m.stim)) & (np.abs(m.rest / m.rest_se) > zc) & (np.abs(m.stim / m.stim_se) > zc))
    m = m.assign(mm_two_endpoint=sup)[["regulator", "target_ensg", "rest", "mm_two_endpoint"]]
    e = e.merge(m, on=["regulator", "target_ensg"], how="left", validate="one_to_one")
    e["mm_two_endpoint"] = e.mm_two_endpoint.fillna(False).astype(bool)
    assert int(e.mm_two_endpoint.sum()) == 2465
    # the fitted signs must carry the census orientation
    s2 = e[e.mm_two_endpoint]
    assert (np.sign(s2.rest) == np.sign(s2.lfc_Rest)).all(), "fitted rest sign differs from census"
    return e


def decile_test(e: pd.DataFrame) -> pd.DataFrame:
    """Published section-A test (target_aware_regulator_null.published_test), deciles on this edge set."""
    g = (e.groupby("regulator").agg(n_both=("rev", "size"), n_inv=("rev", "sum"))
         .reset_index().rename(columns={"regulator": "gene"}))
    g["rate"] = g.n_inv / g.n_both
    g["decile"] = pd.qcut(g.n_both, TA.N_DECILES, labels=False, duplicates="drop")
    dec_n = g.groupby("decile").n_both.transform("sum")
    dec_k = g.groupby("decile").n_inv.transform("sum")
    g["other_n"], g["other_k"] = dec_n - g.n_both, dec_k - g.n_inv
    g["p_expected"] = g.other_k / g.other_n
    g["enrichment_vs_decile"] = g.rate / g.p_expected
    g["p_two_sided"] = [float(fisher_exact([[int(k), int(n - k)], [int(ok), int(on - ok)]],
                                           alternative="two-sided").pvalue)
                        for k, n, ok, on in zip(g.n_inv, g.n_both, g.other_k, g.other_n)]
    g["q_two_sided"] = multipletests(g.p_two_sided, method="fdr_bh")[1]
    g["direction"] = np.where(g.enrichment_vs_decile >= 1, "up", "down")
    return g


def target_aware(e: pd.DataFrame, g: pd.DataFrame) -> tuple[pd.DataFrame, dict, dict]:
    """target_aware_regulator_null.main, simulation part, on this edge set (same seed and draw order)."""
    rng = np.random.default_rng(TA.SEED)
    p_loo, prior = TA.target_probabilities(e)
    e = e.assign(decile=e.regulator.map(dict(zip(g.gene, g.decile))))
    off = np.log(p_loo / (1 - p_loo))
    X = sm.add_constant(pd.get_dummies(e.decile.astype(int), prefix="d", drop_first=True).astype(float))
    fit = sm.GLM(e.rev.to_numpy(float), X.to_numpy(float), family=sm.families.Binomial(), offset=off).fit()
    p_edge = 1.0 / (1.0 + np.exp(-(off + X.to_numpy(float) @ fit.params)))
    calib = {"expected_total": float(p_edge.sum()), "observed_total": int(e.rev.sum())}
    tgt_obs = e.groupby("target").rev.sum()
    tgt_exp = pd.Series(p_edge, index=e.index).groupby(e.target).sum()
    calib["target_margin_r"] = float(np.corrcoef(tgt_obs.loc[tgt_exp.index], tgt_exp)[0, 1])
    reg_codes, reg_names = pd.factorize(e.regulator, sort=True)
    n_reg = len(reg_names)
    obs = np.bincount(reg_codes, weights=e.rev.to_numpy(float), minlength=n_reg)
    ge, le = np.zeros(n_reg, np.int64), np.zeros(n_reg, np.int64)
    s1, s2 = np.zeros(n_reg), np.zeros(n_reg)
    mods = {"SAGA (6 subunits)": set(SAGA), "Mediator / CDK8": TA.COMPLEXES["Mediator / CDK8"]}
    mix = {k: np.flatnonzero(e.regulator.isin(v).to_numpy()) for k, v in mods.items()}
    mobs = {k: float(e.rev.to_numpy()[ix].sum()) for k, ix in mix.items()}
    mdraw = {k: np.empty(TA.N_SIM) for k in mods}
    focal_idx = {f: int(np.flatnonzero(reg_names == f)[0]) for f in FOCAL if f in set(reg_names)}
    fdraw = {f: np.empty(TA.N_SIM) for f in focal_idx}
    for b in range(TA.N_SIM):
        sim = (rng.random(len(p_edge)) < p_edge).astype(np.float64)
        c = np.bincount(reg_codes, weights=sim, minlength=n_reg)
        ge += c >= obs
        le += c <= obs
        s1 += c
        s2 += c * c
        for k, ix in mix.items():
            mdraw[k][b] = sim[ix].sum()
        for f, i in focal_idx.items():
            fdraw[f][b] = c[i]
    p_two = np.minimum(1.0, 2 * np.minimum((ge + 1) / (TA.N_SIM + 1), (le + 1) / (TA.N_SIM + 1)))
    mean = s1 / TA.N_SIM
    res = pd.DataFrame({"gene": reg_names, "n_inv": obs.astype(int), "expected_target_aware": mean,
                        "sd_target_aware": np.sqrt(np.maximum(s2 / TA.N_SIM - mean ** 2, 0)),
                        "p_target_aware": p_two, "q_target_aware": multipletests(p_two, method="fdr_bh")[1]})
    eff = {}
    for name, draws, o in ([(k, mdraw[k], mobs[k]) for k in mods] +
                           [(f, fdraw[f], float(obs[i])) for f, i in focal_idx.items()]):
        lo, hi = np.percentile(draws, [2.5, 97.5])
        eff[name] = {"observed": int(o), "expected": float(draws.mean()),
                     "obs_over_exp": float(o / draws.mean()) if draws.mean() > 0 else None,
                     "simulated_95": [float(lo), float(hi)],
                     "p_upper": float(((draws >= o).sum() + 1) / (TA.N_SIM + 1))}
    return res, eff, calib


def subset_report(name: str, e: pd.DataFrame, rng: np.random.Generator) -> tuple[dict, pd.DataFrame | None]:
    n_rev = int(e.rev.sum())
    rep = {"eligible_edges": int(len(e)), "reversals": n_rev, "reversal_rate": n_rev / len(e),
           "regulators": int(e.regulator.nunique()), "targets": int(e.target_ensg.nunique()),
           "regulators_with_reversal": int(e[e.rev == 1].regulator.nunique())}
    c = e[np.sign(e.lfc_Rest) != 0].dropna(subset=["lfc_Rest"]).copy()
    c["is_rev"], c["pos"] = c.rev, (c.lfc_Rest > 0).astype(int)
    t = TC.target_table(c)
    rep["coherence"] = TC.summarise(t, rng) if len(t) else {"n_targets": 0}
    if n_rev < MIN_REV:
        rep["enrichment"] = f"not estimated: {n_rev} reversals (< {MIN_REV})"
        return rep, None
    g = decile_test(e)
    res, eff, calib = target_aware(e, g)
    res = res.merge(g[["gene", "n_both", "decile", "enrichment_vs_decile", "q_two_sided", "direction"]],
                    on="gene", how="left")
    res["subset"] = name
    up = (res.q_two_sided < 0.05) & (res.direction == "up")
    dn = (res.q_two_sided < 0.05) & (res.direction == "down")
    ta_up = (res.q_target_aware < 0.05) & (res.n_inv > res.expected_target_aware)
    rep["enrichment"] = {"decile_enriched": int(up.sum()), "decile_depleted": int(dn.sum()),
                         "target_aware_enriched": int(ta_up.sum()), "calibration": calib,
                         "focal_and_modules": eff,
                         "focal_q_target_aware": {f: float(res.loc[res.gene == f, "q_target_aware"].iloc[0])
                                                  for f in FOCAL if f in set(res.gene)}}
    return rep, res


def main() -> None:
    e = load()
    rng = np.random.default_rng(20261208)
    # ---- reproduction on the full census
    g = decile_test(e)
    pub = pd.read_csv(TA.PUBLISHED)[["gene", "q_two_sided"]].merge(g[["gene", "q_two_sided"]], on="gene",
                                                                     suffixes=("_pub", ""))
    assert len(pub) == 617 and np.allclose(pub.q_two_sided, pub.q_two_sided_pub, atol=1e-12)
    res_full, eff_full, _ = target_aware(e, g)
    stored = pd.read_csv(TA.OUT_CSV).set_index("gene").loc[res_full.gene]
    assert np.allclose(res_full.expected_target_aware.to_numpy(), stored.expected_target_aware.to_numpy(),
                       rtol=0, atol=1e-9), "target-aware null not reproduced"
    assert np.allclose(res_full.q_target_aware.to_numpy(), stored.q_target_aware.to_numpy(), atol=1e-12)
    print("[reproduced] decile test and target-aware null match the stored R1 results exactly", flush=True)

    subsets = {"full_census": e,
               "padj_0.05": e[(e.adjp_Rest < 0.05) & (e.adjp_Stim48 < 0.05)],
               "padj_0.01": e[(e.adjp_Rest < 0.01) & (e.adjp_Stim48 < 0.01)],
               "both_abs_lfc_gt_0.5": e[e.weaker > 0.5]}
    subsets["mm_two_endpoint"] = e[(e.kind == "stable") | e.mm_two_endpoint]
    out = {"_what": "R2 Major 4: enrichment and convergence re-tested in stricter subsets, nulls refitted per subset",

           "n_sim": TA.N_SIM, "seed_target_aware": TA.SEED, "subsets": {}}
    tables = []
    for name, s in subsets.items():
        rep, res = subset_report(name, s.copy(), rng)
        out["subsets"][name] = rep
        if res is not None:
            tables.append(res)
        en = rep["enrichment"]
        print(f"{name}: {rep['reversals']}/{rep['eligible_edges']} reversals; coherence "
              f"{rep['coherence'].get('observed', float('nan')):.3f} vs {rep['coherence'].get('null_mean', float('nan')):.3f}"
              f" ({rep['coherence'].get('n_targets')} targets); "
              + (f"decile-enriched {en['decile_enriched']}, target-aware {en['target_aware_enriched']}; "
                 f"SAGA {en['focal_and_modules']['SAGA (6 subunits)']['obs_over_exp']:.2f}x, CCNC "
                 f"{en['focal_and_modules'].get('CCNC', {}).get('obs_over_exp', float('nan')):.2f}x"
                 if isinstance(en, dict) else en), flush=True)
    full = out["subsets"]["full_census"]["coherence"]
    assert full["n_targets"] == 910 and full["n_single_orientation"] == 631, "coherence not reproduced"
    pd.concat(tables).to_csv(OUT_CSV, index=False, float_format="%.6g")
    OUT_JSON.write_text(json.dumps(out, indent=1, default=float))


if __name__ == "__main__":
    main()
