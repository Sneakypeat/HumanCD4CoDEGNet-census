#!/usr/bin/env python3
"""B6 (R3.6): does target-level directional coherence survive adjustment for target properties?

The published statistic (scripts/analysis/target_theory_decisive.py, D1, rerun unchanged and reproduced
byte for byte before this script was written): among targets with >= 2 reversing edges and at
least one non-reversing edge, 631 of 910 (69.3%) are single-orientation, meaning every reversing
edge on the target has the same resting sign. The null permutes WHICH of a target's edges reverse,
holding the target's resting-sign composition and reversal count fixed; it averages 46.7%.

Reviewer 3 asks whether coherence persists after adjusting for baseline target expression,
activation-induced change, connectivity and detection variability.

What the existing null already does, and what it does not. Each target is compared only with its
own edges, so anything constant over a target (its expression, induction, in-degree, detection)
cannot by itself create the excess. A target property could still matter if coherence beyond the
null were confined to, say, highly induced or poorly detected targets. That is testable: the
excess is computed inside strata of each property, and in a model that adjusts for all of them
at once.

The null is exact here. Under within-target permutation the k reversing edges are a random
k-subset of the target's n edges, n_pos of them positive at rest, so the target is
single-orientation with hypergeometric probability
    p_t = [C(n_pos, k) + C(n - n_pos, k)] / C(n, k),
independently across targets. The expected count is sum(p_t), its distribution Poisson-binomial
(tail computed exactly), and the published Monte Carlo null mean of 46.7% must be reproduced by
mean(p_t): this is the second check on the reproduction.

Covariates per target (joined by Ensembl ID):
  baseline expression   control-cell mean log1p(CP10K) at rest, mean of four donors
                        (atlas_cellcycle_viability.py over the full raw atlas); census DESeq2
                        baseMean at rest (median over the target's edges) as a cross-check
  induction             log2(48 h / rest) in control cells (ntc_induction.py); signed and |.|
  connectivity          census in-degree (trans edges significant in both states)
  detection             fraction of control cells detecting the target at rest, mean of donors;
                        and its between-donor SD (detection variability)

Adjusted model: logistic regression of the single-orientation indicator with offset logit(p_t)
and the standardised covariates. exp(intercept) is the odds ratio of single orientation over the
null for a target with average covariates; covariate slopes say whether the excess depends on
them. Targets with p_t = 1 (every edge one sign) or p_t = 0 carry no information and are excluded
from the model only. A linear-probability version (U - p_t on the covariates, HC3) is the check.

Activation sensitivity (R2.3 link). The reviewer's concern is a target-level artefact tied to
activation state, acting through regulators that blunt activation. The same test is rerun using
only edges from regulators whose knockdown leaves activation unchanged at tertile resolution
(|activation score| < 0.05, activation_blunting.per_regulator.csv), and from blunting regulators
for contrast.

Writes data/revision/target_adjusted_coherence.json
       data/revision/target_adjusted_coherence.per_target.csv
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy.special import expit, gammaln, logit

ROOT = Path(__file__).resolve().parents[2]
REV = ROOT / "data/revision"
CCV = REV / "cellcycle_viability"
SEED = 20261124
N_BOOT = 2000
NEUTRAL = 0.05


def log_comb(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    a, b = np.asarray(a, float), np.asarray(b, float)
    out = gammaln(a + 1) - gammaln(b + 1) - gammaln(a - b + 1)
    return np.where(b > a, -np.inf, out)


def p_single_orientation(n, n_pos, k) -> np.ndarray:
    base = log_comb(n, k)
    return np.exp(log_comb(n_pos, k) - base) + np.exp(log_comb(np.asarray(n) - n_pos, k) - base)


def poisson_binomial_upper(p: np.ndarray, x: int) -> float:
    """P(sum of independent Bernoulli(p) >= x), exact by dynamic programming."""
    dist = np.zeros(len(p) + 1)
    dist[0] = 1.0
    for i, q in enumerate(p):
        dist[1:i + 2] = dist[1:i + 2] * (1 - q) + dist[0:i + 1] * q
        dist[0] *= (1 - q)
    return float(dist[x:].sum())


def target_table(e: pd.DataFrame) -> pd.DataFrame:
    """Per-target n, n_pos, k, single-orientation flag, on the D1 eligibility rule."""
    n_rev = e.groupby("target_ensg").is_rev.transform("sum")
    n_all = e.groupby("target_ensg").target_ensg.transform("size")
    d = e[(n_rev >= 2) & (n_all > n_rev)]
    rev = d[d.is_rev == 1]
    t = d.groupby("target_ensg").agg(target=("target", "first"), n=("pos", "size"),
                                     n_pos=("pos", "sum"), k=("is_rev", "sum"))
    t["k_pos_rev"] = rev.groupby("target_ensg").pos.sum().reindex(t.index).fillna(0)
    t["U"] = ((t.k_pos_rev == 0) | (t.k_pos_rev == t.k)).astype(int)
    t["p_null"] = p_single_orientation(t.n.to_numpy(), t.n_pos.to_numpy(), t.k.to_numpy())
    return t


def summarise(t: pd.DataFrame, rng: np.random.Generator | None = None) -> dict:
    obs, exp_ = int(t.U.sum()), float(t.p_null.sum())
    var = float((t.p_null * (1 - t.p_null)).sum())
    out = {"n_targets": int(len(t)), "n_single_orientation": obs,
           "observed": obs / len(t), "null_mean": exp_ / len(t),
           "excess": (obs - exp_) / len(t),
           "z": (obs - exp_) / np.sqrt(var) if var > 0 else float("nan"),
           "p_exact_one_sided": poisson_binomial_upper(t.p_null.to_numpy(), obs)}
    if rng is not None and len(t) >= 20:
        u, p = t.U.to_numpy(), t.p_null.to_numpy()
        idx = rng.integers(0, len(t), size=(N_BOOT, len(t)))
        ex = (u[idx] - p[idx]).mean(axis=1)
        out["excess_boot95"] = [float(np.quantile(ex, 0.025)), float(np.quantile(ex, 0.975))]
    return out


def main() -> None:
    rng = np.random.default_rng(SEED)
    e = pd.read_csv(ROOT / "data/census/census_master_edges.csv.gz",
                    usecols=["regulator", "regulator_ensg", "target", "target_ensg", "kind",
                             "lfc_Rest", "baseMean_Rest", "is_self"])
    e = e[~e.is_self.astype(bool)].copy()
    assert len(e) == 83_489 and int((e.kind == "rev").sum()) == 4_379
    indeg = e.groupby("target_ensg").size().rename("in_degree")
    base_mean = e.groupby("target_ensg").baseMean_Rest.median().rename("baseMean_Rest")
    # identical preprocessing to target_theory_decisive.py D1
    e = e[np.sign(e.lfc_Rest) != 0].dropna(subset=["lfc_Rest"])
    e["is_rev"] = (e.kind == "rev").astype(int)
    e["pos"] = (e.lfc_Rest > 0).astype(int)

    t = target_table(e)
    pub = json.loads((ROOT / "data/census/target_theory_decisive.json").read_text())
    pub = pub["D1_conditional_on_target_sign_composition"]["min_rev_2"]
    assert len(t) == pub["n_targets"] == 910 and int(t.U.sum()) == pub["n_unanimous_observed"] == 631
    # the exact null mean must sit inside the published Monte Carlo null interval
    assert pub["null_q025"] <= t.p_null.mean() <= pub["null_q975"], t.p_null.mean()
    assert abs(t.p_null.mean() - pub["null_mean"]) < 0.005, (t.p_null.mean(), pub["null_mean"])

    # ---- covariates, by Ensembl ID
    ind = pd.read_csv(REV / "ntc_induction.tsv", sep="\t").set_index("target_ensg").induction
    g = pd.read_csv(CCV / "ntc_gene_stats.csv.gz")
    assert g.groupby(["donor", "state"]).size().nunique() == 1 and g.donor.nunique() == 4
    rest = g[g.state == "Rest"].groupby("gene_ensg")
    cov = pd.DataFrame({
        "expr_ntc_rest": rest.mean_log1p.mean(),
        "detect_rest": rest.det_frac.mean(),
        "detect_rest_donor_sd": rest.det_frac.std(ddof=1)})
    t = t.join(cov).join(ind.rename("induction")).join(indeg).join(base_mean)
    t["abs_induction"] = t.induction.abs()
    t["log10_baseMean_Rest"] = np.log10(t.baseMean_Rest)
    t["log10_in_degree"] = np.log10(t.in_degree)
    covs = ["expr_ntc_rest", "induction", "abs_induction", "log10_in_degree", "detect_rest",
            "detect_rest_donor_sd"]
    miss = {c: int(t[c].isna().sum()) for c in covs + ["log10_baseMean_Rest"]}
    assert max(miss.values()) <= 0.02 * len(t), f"covariate coverage too low: {miss}"
    rho_check = float(t[["expr_ntc_rest", "log10_baseMean_Rest"]].corr(method="spearman").iloc[0, 1])
    assert rho_check > 0.7, f"atlas control-cell expression disagrees with census baseMean: {rho_check}"

    out: dict = {"_what": "target-level single-orientation coherence adjusted for target properties",
                 "_null": "exact within-target hypergeometric; independent across targets",
                 "seed": SEED, "n_boot": N_BOOT,
                 "reproduction": {"published_observed": pub["observed"],
                                  "published_mc_null_mean": pub["null_mean"],
                                  "published_mc_null_95": [pub["null_q025"], pub["null_q975"]],
                                  "exact_null_mean": float(t.p_null.mean())},
                 "covariate_missing": miss,
                 "spearman_ntc_expression_vs_census_baseMean": rho_check,
                 "overall": summarise(t, rng)}

    # ---- stratified: quartiles of each covariate (signed induction also by sign class)
    strata = {}
    for c in covs + ["log10_baseMean_Rest"]:
        d = t.dropna(subset=[c])
        q = pd.qcut(d[c].rank(method="first"), 4, labels=["Q1", "Q2", "Q3", "Q4"])
        strata[c] = {str(k): {**summarise(s, rng),
                              "range": [float(s[c].min()), float(s[c].max())]}
                     for k, s in d.groupby(q, observed=True)}
    cls = pd.cut(t.induction, [-np.inf, -1, 1, np.inf], labels=["repressed", "flat", "induced"])
    strata["induction_class_|log2|>1"] = {str(k): summarise(s, rng)
                                          for k, s in t.groupby(cls, observed=True)}
    out["stratified"] = strata
    out["min_stratum_excess"] = float(min(v["excess"] for s in strata.values() for v in s.values()))

    # ---- adjusted models
    m = t.dropna(subset=covs).copy()
    m = m[(m.p_null > 0) & (m.p_null < 1)]
    Z = (m[covs] - m[covs].mean()) / m[covs].std(ddof=1)
    X = sm.add_constant(Z)
    glm = sm.GLM(m.U, X, family=sm.families.Binomial(), offset=logit(m.p_null)).fit()
    ci = glm.conf_int()
    out["adjusted_logistic_offset"] = {
        "n_targets": int(len(m)),
        "n_excluded_degenerate_null": int(len(t.dropna(subset=covs)) - len(m)),
        "odds_ratio_vs_null_at_mean_covariates": float(np.exp(glm.params["const"])),
        "or_95ci": [float(np.exp(ci.loc["const", 0])), float(np.exp(ci.loc["const", 1]))],
        "p_intercept": float(glm.pvalues["const"]),
        "adjusted_single_orientation_at_mean": float(expit(logit(m.p_null.mean()) + glm.params["const"])),
        "slopes_per_sd": {c: {"log_or": float(glm.params[c]), "ci": [float(ci.loc[c, 0]), float(ci.loc[c, 1])],
                              "p": float(glm.pvalues[c])} for c in covs}}
    lp = sm.OLS(m.U - m.p_null, X).fit(cov_type="HC3")
    out["adjusted_linear_check"] = {"excess_at_mean": float(lp.params["const"]),
                                    "ci": [float(lp.conf_int().loc["const", 0]),
                                           float(lp.conf_int().loc["const", 1])],
                                    "p": float(lp.pvalues["const"])}

    # ---- activation sensitivity: edges from activation-neutral vs blunting regulators only
    act = pd.read_csv(REV / "activation_blunting.per_regulator.csv")[["gene", "act_score_Stim48hr"]]
    emap = pd.read_csv(REV / "regulator_ensg_map.csv")
    act = act.merge(emap, on="gene", how="inner").set_index("regulator_ensg").act_score_Stim48hr
    e["act"] = e.regulator_ensg.map(act)
    sens = {}
    for name, mask in (("neutral_|score|<0.05", e.act.abs() < NEUTRAL),
                       ("blunting_score<-0.05", e.act < -NEUTRAL),
                       ("accelerating_score>0.05", e.act > NEUTRAL)):
        ts = target_table(e[mask])
        sens[name] = {**summarise(ts, rng), "n_regulators": int(e[mask].regulator_ensg.nunique())}
    out["activation_sensitivity"] = sens

    t.reset_index().to_csv(REV / "target_adjusted_coherence.per_target.csv", index=False,
                           float_format="%.6g")
    (REV / "target_adjusted_coherence.json").write_text(json.dumps(out, indent=1, default=float))
    o = out["overall"]
    print(f"overall {o['n_single_orientation']}/{o['n_targets']} = {o['observed']:.4f}, exact null "
          f"{o['null_mean']:.4f}, z {o['z']:.2f}, p {o['p_exact_one_sided']:.2e}")
    a = out["adjusted_logistic_offset"]
    print(f"adjusted OR {a['odds_ratio_vs_null_at_mean_covariates']:.2f} {a['or_95ci']} "
          f"p {a['p_intercept']:.2e}; min stratum excess {out['min_stratum_excess']:.3f}")
    for c, s in strata.items():
        print(c, {k: round(v["excess"], 3) for k, v in s.items()})
    for k, v in sens.items():
        print(k, v["n_targets"], round(v["observed"], 3), round(v["null_mean"], 3), f"{v['p_exact_one_sided']:.2e}")


if __name__ == "__main__":
    main()
