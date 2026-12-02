#!/usr/bin/env python3
"""R3.2 (part of B3): does reversal probability track knockdown strength, guide efficiency or the
regulator's own baseline expression?

Reviewer 3 (major 2) asks whether reversal probability varies with on-target knockdown magnitude,
guide efficiency and baseline regulator expression. A weak or uneven knockdown is the obvious way
a perturbation could produce sign changes that are measurement rather than biology: a knockdown
that barely lowers its target leaves effects near zero, where signs are fragile.

Per regulator (the 617 census regulators):
  outcome    n_rev of n_edges census trans edges (reversal fraction);
  knockdown  on-target log2 fold change of the regulator's own gene in the pooled fit
             (GWCD4i.DE_stats.h5ad, log_fc layer at the regulator's own column), mean of Rest and
             Stim48hr; magnitude = minus that value;
  guide efficiency  the same on-target log2 fold change in each guide's own fit (by_guide.h5mu,
             via guide_level_extract.npz); the WEAKER guide's knockdown is the efficiency measure,
             and |guide 1 - guide 2| the discordance between guides;
  baseline   log10 baseMean of the regulator's gene at Rest from the pooled fit's obs
             (target_baseMean), checked against a second estimate: the median census baseMean of
             that gene where it appears as a target of other regulators.
Models: regulator-level binomial GLM with quasi-binomial dispersion (n_rev of n_edges, with log
out-degree as covariate), each covariate alone and all jointly; rank partial correlations with log
out-degree removed; and an edge-level logistic GEE clustered on regulator as the per-edge version.
Exploratory, not requested: the change in knockdown between states (Stim48hr minus Rest).

Writes data/revision/regulator_knockdown_covariates.json and
data/revision/regulator_knockdown_covariates.per_regulator.csv
"""
from __future__ import annotations

import json
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy import stats

ROOT = Path(__file__).resolve().parents[2]
POOLED = ROOT.parent / "data/GWCD4i.DE_stats.h5ad"
EXTRACT = ROOT / "data/revision/guide_level_extract.npz"
CENSUS = ROOT / "data/census/census_master_edges.csv.gz"
ELIG = ROOT / "data/census/eligible_regulators_618.tsv"
OUT = ROOT / "data/revision/regulator_knockdown_covariates.json"
OUT_REG = ROOT / "data/revision/regulator_knockdown_covariates.per_regulator.csv"
STATES = ("Rest", "Stim48hr")


def h5col(g: h5py.Group, k: str) -> np.ndarray:
    x = g[k]
    if isinstance(x, h5py.Group):
        cats = np.array([c.decode() if isinstance(c, bytes) else c for c in x["categories"][:]],
                        dtype=object)
        return cats[x["codes"][:]]
    v = x[:]
    if v.dtype.kind in "SO":
        v = np.array([s.decode() if isinstance(s, bytes) else s for s in v], dtype=object)
    return v


def pooled_ontarget(regs: set) -> pd.DataFrame:
    with h5py.File(POOLED, "r") as f:
        obs = pd.DataFrame({k: h5col(f["obs"], k) for k in
                            ("target_contrast", "culture_condition", "ontarget_effect_size",
                             "target_baseMean", "guide_correlation_all", "n_cells_target",
                             "n_guides")})
        var = pd.Index(h5col(f["var"], "gene_ids").astype(str))
        assert var.is_unique
        obs["row"] = np.arange(len(obs))
        sel = obs[obs.target_contrast.isin(regs) & obs.culture_condition.isin(STATES)].copy()
        rows = np.sort(sel.row.to_numpy())
        sel = sel.set_index("row").loc[rows].reset_index()
        lfc = f["layers"]["log_fc"][rows, :]
        z = f["layers"]["zscore"][rows, :]
    col = pd.Series(np.arange(len(var)), index=var)
    j = sel.target_contrast.map(col)
    ok = j.notna().to_numpy()
    sel["ontarget_lfc"] = np.nan
    sel["ontarget_z"] = np.nan
    sel.loc[ok, "ontarget_lfc"] = lfc[np.flatnonzero(ok), j[ok].astype(int).to_numpy()]
    sel.loc[ok, "ontarget_z"] = z[np.flatnonzero(ok), j[ok].astype(int).to_numpy()]
    return sel


def guide_ontarget(regs: set) -> pd.DataFrame:
    zf = np.load(EXTRACT, allow_pickle=False)
    out = []
    for g in ("guide_1", "guide_2"):
        obs = pd.DataFrame(json.loads(str(zf[f"{g}__obs_json"])))
        var = pd.Index(zf[f"{g}__var"].astype(str))
        col = pd.Series(np.arange(len(var)), index=var)
        lfc = zf[f"{g}__log_fc"]
        j = obs.target_contrast.map(col)
        v = np.full(len(obs), np.nan)
        ok = j.notna().to_numpy()
        v[ok] = lfc[np.flatnonzero(ok), j[ok].astype(int).to_numpy()]
        out.append(pd.DataFrame({"regulator_ensg": obs.target_contrast, "state": obs.culture_condition,
                                 "guide": g, "ontarget_lfc": v}))
    d = pd.concat(out)
    d = d[d.regulator_ensg.isin(regs)]
    w = d.pivot_table(index="regulator_ensg", columns=["guide", "state"], values="ontarget_lfc")
    r = pd.DataFrame(index=w.index)
    for g in ("guide_1", "guide_2"):
        cols = [(g, s) for s in STATES]
        r[f"kd_{g}"] = -w.reindex(columns=cols).mean(axis=1, skipna=False) \
            if all(c in w.columns for c in cols) else np.nan
    return r


def zs(x: pd.Series) -> pd.Series:
    return (x - x.mean()) / x.std()


def glm(d: pd.DataFrame, cov: list[str]) -> dict:
    d = d.dropna(subset=cov)
    X = sm.add_constant(pd.concat([np.log(d.n_edges).rename("log_outdeg")] +
                                  [zs(d[c]).rename(c) for c in cov], axis=1))
    y = np.column_stack([d.n_rev, d.n_edges - d.n_rev])
    # quasi-binomial: dispersion = Pearson chi2 / residual df from the unscaled fit. Do NOT use
    # fit(scale="X2") with a two-column binomial endog: statsmodels then computes the Pearson
    # statistic on the proportion scale and returns ~0.2 where the true value is ~10, which
    # shrinks every standard error about seven-fold (caught 24 Nov 2026).
    m0 = sm.GLM(y, X, family=sm.families.Binomial()).fit()
    phi = float(m0.pearson_chi2 / m0.df_resid)
    m = sm.GLM(y, X, family=sm.families.Binomial()).fit(scale=phi)
    ci = m.conf_int()
    return {"n_regulators": int(len(d)), "dispersion": float(m.scale),
            "terms": {c: {"or_per_sd": float(np.exp(m.params[c])),
                          "ci95": [float(np.exp(ci.loc[c, 0])), float(np.exp(ci.loc[c, 1]))],
                          "p": float(m.pvalues[c])} for c in cov}}


def partial_spearman(d: pd.DataFrame, c: str) -> dict:
    d = d.dropna(subset=[c])
    r = lambda v: stats.rankdata(v)                                  # noqa: E731
    xo = r(np.log(d.n_edges))
    res = []
    for v in (r(d.rev_frac), r(d[c])):
        b = np.polyfit(xo, v, 1)
        res.append(v - np.polyval(b, xo))
    rho, p = stats.pearsonr(*res)
    return {"n": int(len(d)), "partial_rho": float(rho), "p": float(p)}


def gee(E: pd.DataFrame, reg: pd.DataFrame, cov: list[str]) -> dict:
    d = E.merge(reg[["regulator_ensg", "n_edges"] + cov], on="regulator_ensg").dropna(subset=cov)
    X = sm.add_constant(pd.concat([np.log(d.n_edges).rename("log_outdeg")] +
                                  [((d[c] - reg[c].mean()) / reg[c].std()).rename(c) for c in cov],
                                  axis=1))
    m = sm.GEE(d.is_rev.astype(int), X, groups=d.regulator_ensg, family=sm.families.Binomial(),
               cov_struct=sm.cov_struct.Exchangeable()).fit()
    ci = m.conf_int()
    return {"n_edges": int(len(d)), "n_regulators": int(d.regulator_ensg.nunique()),
            "terms": {c: {"or_per_sd": float(np.exp(m.params[c])),
                          "ci95": [float(np.exp(ci.loc[c, 0])), float(np.exp(ci.loc[c, 1]))],
                          "p": float(m.pvalues[c])} for c in cov}}


def main() -> None:
    E = pd.read_csv(CENSUS, usecols=["regulator", "regulator_ensg", "target_ensg", "is_self",
                                     "kind", "baseMean_Rest"])
    selfrows = E[E.is_self.astype(bool)]
    E = E[~E.is_self.astype(bool)].reset_index(drop=True)
    assert len(E) == 83489 and int((E.kind == "rev").sum()) == 4379
    E["is_rev"] = E.kind == "rev"
    reg = E.groupby(["regulator_ensg", "regulator"]).agg(n_edges=("is_rev", "size"),
                                                         n_rev=("is_rev", "sum")).reset_index()
    assert reg.regulator_ensg.is_unique
    assert reg.n_edges.sum() == 83489 and reg.n_rev.sum() == 4379
    assert int(reg.set_index("regulator").loc["CCNC", "n_rev"]) == 288      # A3 / published
    reg["rev_frac"] = reg.n_rev / reg.n_edges
    elig = pd.read_csv(ELIG, sep="\t")
    regs = set(reg.regulator_ensg)
    assert regs <= set(elig.regulator_id)

    P = pooled_ontarget(regs)
    w = P.pivot(index="target_contrast", columns="culture_condition")
    reg = reg.set_index("regulator_ensg")
    reg["kd_pooled_Rest"] = -w[("ontarget_lfc", "Rest")]
    reg["kd_pooled_Stim48hr"] = -w[("ontarget_lfc", "Stim48hr")]
    reg["kd_pooled"] = reg[["kd_pooled_Rest", "kd_pooled_Stim48hr"]].mean(axis=1, skipna=False)
    reg["kd_change_stim_minus_rest"] = reg.kd_pooled_Stim48hr - reg.kd_pooled_Rest
    reg["log10_baseline_Rest"] = np.log10(w[("target_baseMean", "Rest")])
    reg["guide_correlation_all"] = w[("guide_correlation_all", "Rest")]
    reg["n_guides"] = w[("n_guides", "Rest")]
    gk = guide_ontarget(regs)
    reg = reg.join(gk)
    two = reg[["kd_guide_1", "kd_guide_2"]].notna().all(axis=1)
    reg["kd_weaker_guide"] = np.where(two, reg[["kd_guide_1", "kd_guide_2"]].min(axis=1), np.nan)
    reg["guide_discordance"] = np.where(two, (reg.kd_guide_1 - reg.kd_guide_2).abs(), np.nan)
    # second estimate of baseline: the gene as a census target of OTHER regulators
    bm = E.groupby("target_ensg").baseMean_Rest.median()
    reg["log10_baseline_census_target"] = np.log10(reg.index.to_series().map(bm))
    reg = reg.reset_index()

    # what is ontarget_effect_size? record its relation to the on-target lfc and z-score
    diag = {"ontarget_effect_size_vs_lfc_spearman": float(stats.spearmanr(
                P.ontarget_effect_size, P.ontarget_lfc, nan_policy="omit").statistic),
            "ontarget_effect_size_vs_zscore_spearman": float(stats.spearmanr(
                P.ontarget_effect_size, P.ontarget_z, nan_policy="omit").statistic),
            "ontarget_effect_size_equals_zscore_max_abs_diff": float(np.nanmax(np.abs(
                P.ontarget_effect_size - P.ontarget_z)))}
    checks = {
        "n_regulators": int(len(reg)),
        "n_with_pooled_kd": int(reg.kd_pooled.notna().sum()),
        "n_with_both_guides": int(two.sum()),
        "kd_pooled_median_log2": float(reg.kd_pooled.median()),
        "kd_pooled_vs_mean_guide_spearman": float(stats.spearmanr(
            reg.kd_pooled, reg[["kd_guide_1", "kd_guide_2"]].mean(axis=1), nan_policy="omit").statistic),
        "baseline_two_estimates_spearman": float(stats.spearmanr(
            reg.log10_baseline_Rest, reg.log10_baseline_census_target, nan_policy="omit").statistic),
        "n_baseline_census_target": int(reg.log10_baseline_census_target.notna().sum()),
        "self_rows_in_census": int(len(selfrows)),
    }

    covs = ["kd_pooled", "kd_weaker_guide", "guide_discordance", "log10_baseline_Rest"]
    res = {"_what": "R3.2: reversal probability vs knockdown, guide efficiency, baseline expression",
           "diagnostics": diag, "checks": checks,
           "covariate_spearman_matrix": reg[covs + ["log10_baseline_census_target"]]
           .corr(method="spearman").round(3).to_dict(),
           "glm_each_alone": {c: glm(reg, [c]) for c in covs + ["log10_baseline_census_target"]},
           "glm_joint": glm(reg, ["kd_pooled", "kd_weaker_guide", "log10_baseline_Rest"]),
           "partial_spearman_vs_rev_frac": {c: partial_spearman(reg, c) for c in
                                            covs + ["log10_baseline_census_target"]},
           "gee_edge_level_joint": gee(E, reg, ["kd_pooled", "kd_weaker_guide", "log10_baseline_Rest"]),
           "exploratory_kd_change_between_states": {
               "glm": glm(reg, ["kd_change_stim_minus_rest"]),
               "partial_spearman": partial_spearman(reg, "kd_change_stim_minus_rest")}}
    reg.to_csv(OUT_REG, index=False)
    OUT.write_text(json.dumps(res, indent=1, default=float))
    print(json.dumps(res, indent=1, default=float))


if __name__ == "__main__":
    main()
