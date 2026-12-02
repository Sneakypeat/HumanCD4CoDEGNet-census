#!/usr/bin/env python3
"""A3: does per-regulator reversal enrichment survive a target-aware null? (R3.3)

The published test (`scripts/analysis/regulator_target_structure.py`, section A) compares each
regulator's reversal count with the pooled rate of the OTHER regulators in its own out-degree
decile, by exact conditional hypergeometric test, BH over all 617. That controls connectivity on
the regulator side and nothing on the target side.

Reviewer 3's objection is that targets are not interchangeable. Some genes reverse under many
different perturbations and some reverse under none, so a regulator whose target set happens to
be weighted towards reversal-prone genes will look enriched without doing anything itself. The
decile null cannot see that, because it only ever asks how many of a regulator's edges reverse,
never which genes they landed on.

The null here keeps the bipartite structure the reviewer is pointing at. Every edge retains its
regulator and its target; only the reversal LABEL is redrawn, edge by edge, with a probability
that depends on the target and on out-degree:

  logit P(reversal on edge r->t) = alpha_t + beta_decile(r)

alpha_t is the target's own reversal propensity, estimated LEAVE-ONE-REGULATOR-OUT so that a
regulator never contributes to the expectation it is tested against, and shrunk towards the
global rate by an empirical-Bayes Beta prior fitted by moments across targets. Without
leave-one-out, a regulator that dominates a target's edges would define its own null and no test
could ever reject. beta_decile is fitted by a logistic GLM with the target term as an offset, so
the out-degree control of the published test is retained rather than traded away.

Simulating from this model preserves each target's expected reversal margin and each regulator's
out-degree, but leaves each regulator's reversal COUNT free, which is the quantity under test.
A null that also fixed the regulator margin, which is what a plain curveball swap on the reversal
graph would do, would leave the statistic with no variance at all and could never reject anything.

The complex-level test falls out of the same simulation. SAGA's subunits share targets, so their
individual p-values are not independent and cannot be combined; the pooled reversal count over
the union of member edges can be compared with its own simulated null, and the shared targets are
handled because the simulation respects target propensity.

Reads  data/census/census_master_edges.csv.gz
       data/census/per_regulator_enrichment_all.csv   (published result, reproduced first)
Writes data/revision/target_aware_regulator_null.json
       data/revision/target_aware_per_regulator.csv
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy.stats import fisher_exact
from statsmodels.stats.multitest import multipletests

ROOT = Path(__file__).resolve().parents[2]
CENSUS = ROOT / "data/census/census_master_edges.csv.gz"
PUBLISHED = ROOT / "data/census/per_regulator_enrichment_all.csv"
OUT_JSON = ROOT / "data/revision/target_aware_regulator_null.json"
OUT_CSV = ROOT / "data/revision/target_aware_per_regulator.csv"

SEED = 20260812
N_SIM = 20000
N_DECILES = 10

COMPLEXES = {
    "SAGA HAT": {"SGF29", "TADA2B", "SUPT7L", "SUPT20H", "TADA1", "TAF6L"},
    "Mediator / CDK8": {"CCNC", "MED12", "MED24", "MED15", "MED19", "MED13", "CDK8"},
    "bHLH-PAS TF": {"ARNT", "AHR"},
    "CBP / p300": {"CREBBP", "EP300"},
    "PAF1C": {"LEO1", "PAF1", "CTR9", "CDC73"},
    "cytoskeletal": {"NCKAP1L", "ARHGAP30", "DOCK2"},
}


def load_edges() -> pd.DataFrame:
    e = pd.read_csv(CENSUS, usecols=["regulator", "target", "kind", "is_self"])
    e = e[~e.is_self.astype(bool)].copy()
    e["rev"] = (e.kind == "rev").astype(int)
    assert len(e) == 83489, len(e)
    assert int(e.rev.sum()) == 4379, int(e.rev.sum())
    assert e.regulator.nunique() == 617, e.regulator.nunique()
    return e


def published_test(e: pd.DataFrame) -> pd.DataFrame:
    """Rerun section A of regulator_target_structure.py verbatim, then check it against the
    committed CSV. Reproducing the published number before changing anything is the point."""
    g = (e.groupby("regulator").agg(n_both=("rev", "size"), n_inv=("rev", "sum"))
         .reset_index().rename(columns={"regulator": "gene"}))
    g["rate"] = g.n_inv / g.n_both
    g["decile"] = pd.qcut(g.n_both, N_DECILES, labels=False, duplicates="drop")
    dec_n = g.groupby("decile").n_both.transform("sum")
    dec_k = g.groupby("decile").n_inv.transform("sum")
    g["other_n"] = dec_n - g.n_both
    g["other_k"] = dec_k - g.n_inv
    g["p_expected"] = g.other_k / g.other_n
    g["enrichment_vs_decile"] = g.rate / g.p_expected
    p2 = [float(fisher_exact([[int(k), int(n - k)], [int(ok), int(on - ok)]],
                             alternative="two-sided").pvalue)
          for k, n, ok, on in zip(g.n_inv, g.n_both, g.other_k, g.other_n)]
    g["p_two_sided"] = p2
    g["q_two_sided"] = multipletests(g.p_two_sided, method="fdr_bh")[1]
    g["sig_two_sided"] = g.q_two_sided < 0.05
    g["direction"] = np.where(g.enrichment_vs_decile >= 1, "up", "down")
    g["shown"] = g.n_inv > 0

    pub = pd.read_csv(PUBLISHED)[["gene", "n_both", "n_inv", "q_two_sided", "sig_two_sided",
                                  "direction", "shown_in_fig2a"]]
    chk = g.merge(pub, on="gene", suffixes=("", "_pub"), validate="one_to_one")
    assert len(chk) == 617, len(chk)
    assert (chk.n_both == chk.n_both_pub).all() and (chk.n_inv == chk.n_inv_pub).all()
    assert np.allclose(chk.q_two_sided, chk.q_two_sided_pub, atol=1e-12), "published q drifted"
    shown = g[g.shown]
    n_up = int((shown.sig_two_sided & (shown.direction == "up")).sum())
    n_dn = int((shown.sig_two_sided & (shown.direction == "down")).sum())
    assert (n_up, n_dn) == (49, 42), (n_up, n_dn)
    return g


def target_probabilities(e: pd.DataFrame) -> tuple[np.ndarray, dict]:
    """Leave-one-regulator-out, empirical-Bayes-shrunk reversal propensity per edge.

    The Beta prior is fitted by moments over targets with at least MIN_T edges, because a target
    seen twice carries almost no information about its own rate and would otherwise drag the
    moment estimate. The prior is then applied to every target, including the sparse ones, which
    is exactly what shrinkage is for.
    """
    MIN_T = 5
    tg = e.groupby("target").rev.agg(["sum", "size"]).rename(columns={"sum": "k", "size": "n"})
    p0 = float(e.rev.mean())
    big = tg[tg.n >= MIN_T]
    rates = big.k / big.n
    var = float(rates.var(ddof=1))
    # method of moments for Beta-binomial: var(rate) = p0(1-p0)/(m+1) + sampling noise
    mean_sampling = float((rates * (1 - rates) / big.n).mean())
    excess = max(var - mean_sampling, 1e-9)
    m = max(p0 * (1 - p0) / excess - 1.0, 1.0)      # prior strength, in pseudo-edges
    a, b = p0 * m, (1 - p0) * m

    k_t = e.target.map(tg.k)
    n_t = e.target.map(tg.n)
    rk = e.groupby(["regulator", "target"]).rev.transform("sum")
    rn = e.groupby(["regulator", "target"]).rev.transform("size")
    p_loo = ((k_t - rk + a) / (n_t - rn + a + b)).to_numpy(float)
    assert np.isfinite(p_loo).all() and (p_loo > 0).all() and (p_loo < 1).all()
    return p_loo, {"prior_strength_pseudo_edges": float(m), "global_rate": p0,
                   "n_targets": int(len(tg)), "n_targets_ge5_edges": int(len(big)),
                   "target_rate_min": float(rates.min()), "target_rate_max": float(rates.max())}


def main() -> None:
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(SEED)
    e = load_edges()
    g = published_test(e)
    print(f"[reproduced] 617 regulators, 49 enriched / 42 depleted at q<0.05, "
          f"q matches the committed CSV", flush=True)

    p_loo, prior = target_probabilities(e)
    e = e.assign(decile=e.regulator.map(dict(zip(g.gene, g.decile))))
    assert e.decile.notna().all()

    # out-degree decile effect, fitted ON TOP of the target term so the published degree control
    # is kept rather than replaced
    off = np.log(p_loo / (1 - p_loo))
    X = pd.get_dummies(e.decile.astype(int), prefix="d", drop_first=True).astype(float)
    X = sm.add_constant(X)
    fit = sm.GLM(e.rev.to_numpy(float), X.to_numpy(float),
                 family=sm.families.Binomial(), offset=off).fit()
    eta = off + (X.to_numpy(float) @ fit.params)
    p_edge = 1.0 / (1.0 + np.exp(-eta))
    assert np.isfinite(p_edge).all()

    # calibration: the model must put back the totals it was fitted on
    exp_total = float(p_edge.sum())
    assert abs(exp_total - 4379) / 4379 < 0.02, exp_total
    tgt_obs = e.groupby("target").rev.sum()
    tgt_exp = pd.Series(p_edge, index=e.index).groupby(e.target).sum()
    r_tgt = float(np.corrcoef(tgt_obs.loc[tgt_exp.index], tgt_exp)[0, 1])
    assert r_tgt > 0.8, r_tgt
    print(f"[calibration] expected reversals {exp_total:.0f} vs 4379 observed; "
          f"target-margin correlation r={r_tgt:.3f}", flush=True)

    # ---- simulate
    reg_codes, reg_names = pd.factorize(e.regulator, sort=True)
    n_reg = len(reg_names)
    obs_counts = np.bincount(reg_codes, weights=e.rev.to_numpy(float), minlength=n_reg)
    ge = np.zeros(n_reg, dtype=np.int64)
    le = np.zeros(n_reg, dtype=np.int64)
    sum_c = np.zeros(n_reg)
    sum_c2 = np.zeros(n_reg)

    cx_idx = {name: np.flatnonzero(e.regulator.isin(members).to_numpy())
              for name, members in COMPLEXES.items()}
    cx_obs = {name: float(e.rev.to_numpy()[ix].sum()) for name, ix in cx_idx.items()}
    cx_ge = {name: 0 for name in COMPLEXES}
    cx_le = {name: 0 for name in COMPLEXES}
    cx_draws = {name: np.empty(N_SIM) for name in COMPLEXES}

    for b in range(N_SIM):
        sim = (rng.random(len(p_edge)) < p_edge).astype(np.float64)
        c = np.bincount(reg_codes, weights=sim, minlength=n_reg)
        ge += (c >= obs_counts)
        le += (c <= obs_counts)
        sum_c += c
        sum_c2 += c * c
        for name, ix in cx_idx.items():
            v = float(sim[ix].sum())
            cx_draws[name][b] = v
            cx_ge[name] += v >= cx_obs[name]
            cx_le[name] += v <= cx_obs[name]
        if (b + 1) % 5000 == 0:
            print(f"  {b + 1}/{N_SIM} simulations", flush=True)

    p_up = (ge + 1) / (N_SIM + 1)
    p_dn = (le + 1) / (N_SIM + 1)
    p_two = np.minimum(1.0, 2 * np.minimum(p_up, p_dn))
    q_two = multipletests(p_two, method="fdr_bh")[1]
    mean_c = sum_c / N_SIM
    sd_c = np.sqrt(np.maximum(sum_c2 / N_SIM - mean_c ** 2, 0))

    res = pd.DataFrame({
        "gene": reg_names, "n_both": g.set_index("gene").loc[reg_names, "n_both"].to_numpy(),
        "n_inv": obs_counts.astype(int),
        "expected_target_aware": mean_c, "sd_target_aware": sd_c,
        "z_target_aware": np.where(sd_c > 0, (obs_counts - mean_c) / np.where(sd_c > 0, sd_c, 1), np.nan),
        "p_target_aware": p_two, "q_target_aware": q_two,
    })
    pubg = g.set_index("gene").loc[reg_names]
    res["published_q_two_sided"] = pubg.q_two_sided.to_numpy()
    res["published_sig"] = pubg.sig_two_sided.to_numpy()
    res["published_direction"] = pubg.direction.to_numpy()
    res["sig_target_aware"] = res.q_target_aware < 0.05
    res["direction_target_aware"] = np.where(res.n_inv >= res.expected_target_aware, "up", "down")
    res = res.sort_values("p_target_aware")
    res.to_csv(OUT_CSV, index=False)

    shown = res[res.n_inv > 0]
    pub_up = shown[shown.published_sig & (shown.published_direction == "up")]
    pub_dn = shown[shown.published_sig & (shown.published_direction == "down")]
    out = {
        "_what": "per-regulator reversal enrichment under a target-aware bipartite null",
        "_null": ("logit P(rev) = leave-one-regulator-out shrunk target propensity + out-degree "
                  "decile effect; reversal labels redrawn per edge, regulator reversal count free"),
        "n_simulations": N_SIM,
        "prior": prior,
        "calibration": {"expected_total_reversals": exp_total, "observed_total_reversals": 4379,
                        "target_margin_correlation": r_tgt},
        "decile_effect_logodds": {f"d{i}": float(v) for i, v in enumerate(fit.params)},
        "published": {"n_enriched": int(len(pub_up)), "n_depleted": int(len(pub_dn))},
        "target_aware": {
            "n_enriched": int((shown.sig_target_aware &
                               (shown.direction_target_aware == "up")).sum()),
            "n_depleted": int((shown.sig_target_aware &
                               (shown.direction_target_aware == "down")).sum()),
        },
        "survivors": {
            "enriched_surviving": int(pub_up.sig_target_aware.sum()),
            "enriched_lost": sorted(pub_up[~pub_up.sig_target_aware].gene.tolist()),
            "depleted_surviving": int(pub_dn.sig_target_aware.sum()),
            "depleted_lost": sorted(pub_dn[~pub_dn.sig_target_aware].gene.tolist()),
            "new_under_target_aware": sorted(shown[shown.sig_target_aware &
                                                   ~shown.published_sig].gene.tolist()),
        },
        "focal_regulators": {},
        "complexes": {},
    }
    for gene in ["CCNC", "TADA2B", "SGF29", "ARNT", "AHR", "MED12", "NCKAP1L"]:
        r = res[res.gene == gene]
        if len(r):
            r = r.iloc[0]
            out["focal_regulators"][gene] = {
                "n_both": int(r.n_both), "n_inv": int(r.n_inv),
                "expected": float(r.expected_target_aware), "z": float(r.z_target_aware),
                "p_target_aware": float(r.p_target_aware), "q_target_aware": float(r.q_target_aware),
                "published_q": float(r.published_q_two_sided),
                "survives": bool(r.sig_target_aware)}
    for name in COMPLEXES:
        d = cx_draws[name]
        pu, pd_ = (cx_ge[name] + 1) / (N_SIM + 1), (cx_le[name] + 1) / (N_SIM + 1)
        n_edges = int(len(cx_idx[name]))
        out["complexes"][name] = {
            "n_members_present": int(e[e.regulator.isin(COMPLEXES[name])].regulator.nunique()),
            "n_edges": n_edges, "observed_reversals": cx_obs[name],
            "expected": float(d.mean()), "sd": float(d.std(ddof=1)),
            "p_two_sided": float(min(1.0, 2 * min(pu, pd_))),
            "n_shared_targets": int(
                (e[e.regulator.isin(COMPLEXES[name])].groupby("target").regulator.nunique() > 1).sum()),
        }
    qc = multipletests([v["p_two_sided"] for v in out["complexes"].values()],
                       method="fdr_bh")[1]
    for (name, v), q in zip(out["complexes"].items(), qc):
        v["q_two_sided"] = float(q)

    OUT_JSON.write_text(json.dumps(out, indent=1))

    print(f"\npublished: {out['published']['n_enriched']} enriched / "
          f"{out['published']['n_depleted']} depleted")
    print(f"target-aware: {out['target_aware']['n_enriched']} enriched / "
          f"{out['target_aware']['n_depleted']} depleted")
    print(f"survivors: {out['survivors']['enriched_surviving']}/{out['published']['n_enriched']} "
          f"enriched, {out['survivors']['depleted_surviving']}/{out['published']['n_depleted']} "
          f"depleted")
    for gene, v in out["focal_regulators"].items():
        print(f"  {gene:9s} {v['n_inv']:4d} obs vs {v['expected']:7.1f} expected  "
              f"z={v['z']:6.2f}  q={v['q_target_aware']:.3g}  "
              f"{'SURVIVES' if v['survives'] else 'lost'}")
    for name, v in out["complexes"].items():
        print(f"  {name:18s} {v['observed_reversals']:5.0f} obs vs {v['expected']:7.1f} "
              f"({v['n_edges']} edges, {v['n_shared_targets']} shared targets)  "
              f"q={v['q_two_sided']:.3g}")
    print(f"\nwrote {OUT_JSON.relative_to(ROOT)} and {OUT_CSV.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
