#!/usr/bin/env python3
"""B3, Reviewer 3 major 5 part: does reversal prevalence track target baseline expression, UMI
depth, or cell-cycle state?

The rebuttal committed to two things: test baseline expression and UMI depth directly, and analyse
cell-cycle state together with depth rather than as an independent covariate, because in this atlas
the phase call is partly a depth readout (non-G1 cells carry 1.9 to 2.3 times the UMI of G1 cells;
atlas_qc_cellcycle.py on a 160,000-cell sample; confirmed on the full atlas by
atlas_cellcycle_viability.py).

Edge level, across all 83,489 census edges:
  * target baseline expression: control-cell mean log1p(CP10K) at rest, from the full atlas.
    Reversal rate by decile of target expression, observed against the count expected from each
    regulator's own reversal rate (so regulator burden cannot masquerade as a target effect), and
    a logistic model with one intercept per regulator (odds ratio per SD of expression).
    The census DESeq2 baseMean is the cross-check covariate.
  * cell-cycle targets: are edges onto S or G2M signature genes more likely to reverse, within
    regulator?

Regulator level, 617 census-eligible regulators:
  * UMI depth: the knockdown's log2 mean UMI per cell over the control pool's, at rest and at 48 h
    (full atlas).
  * cell-cycle state, analysed jointly with depth: the depth-matched proliferation index from
    proliferation_viability.py (non-G1 fraction against control cells of the same UMI decile).
    The naive non-G1 shift, which ignores depth, is shown next to it only to measure how much of
    it depth explains.
  * one rank regression of burden on out-degree, both depth shifts and both depth-matched
    proliferation indices (proliferation_viability.rank_model).

Writes data/revision/reversal_covariates_b3.json
"""
from __future__ import annotations

import importlib.util
import json
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy import stats

ROOT = Path(__file__).resolve().parents[2]
_spec = importlib.util.spec_from_file_location("pv", Path(__file__).with_name("proliferation_viability.py"))
PV = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(PV)
REV = ROOT / "data/revision"
CCV = REV / "cellcycle_viability"
MIN_EXPR_COVERAGE = 0.98   # census targets with a control-cell expression value
MIN_RHO_EXPR_CHECK = 0.7   # atlas control-cell expression vs census baseMean


def spearman(x, y) -> dict:
    ok = np.isfinite(x) & np.isfinite(y)
    r = stats.spearmanr(x[ok], y[ok])
    return {"rho": float(r.statistic), "p": float(r.pvalue), "n": int(ok.sum())}


def partial_spearman(x, y, Z) -> dict:
    Z = np.column_stack([Z]) if np.ndim(Z) == 1 else np.asarray(Z)
    ok = np.isfinite(x) & np.isfinite(y) & np.isfinite(Z).all(axis=1)
    rx, ry = stats.rankdata(x[ok]), stats.rankdata(y[ok])
    A = np.column_stack([np.ones(ok.sum())] + [stats.rankdata(z) for z in Z[ok].T])
    res = lambda a: a - A @ np.linalg.lstsq(A, a, rcond=None)[0]      # noqa: E731
    r = stats.pearsonr(res(rx), res(ry))
    return {"rho": float(r.statistic), "p": float(r.pvalue), "n": int(ok.sum())}


def clogit(y: np.ndarray, X: pd.DataFrame, groups: np.ndarray) -> dict:
    """Logistic regression with one intercept per regulator (fixed effects), so each covariate
    is compared only among a regulator's own edges. statsmodels' ConditionalLogit recurses over
    group size and overflows on regulators with thousands of edges; regulators with no reversal
    (or only reversals) carry no within-regulator information and are dropped, as a conditional
    likelihood would drop them."""
    y = pd.Series(y, index=X.index)
    g = pd.Series(groups, index=X.index)
    k = y.groupby(g).transform("sum")
    n = y.groupby(g).transform("size")
    keep = (k > 0) & (k < n)
    D = pd.get_dummies(g[keep], dtype=float)
    Xf = pd.concat([X[keep], D], axis=1)
    f = sm.GLM(y[keep], Xf, family=sm.families.Binomial()).fit()
    ci = f.conf_int()
    out = {c: {"or_per_sd": float(np.exp(f.params[c])),
               "ci": [float(np.exp(ci.loc[c, 0])), float(np.exp(ci.loc[c, 1]))],
               "p": float(f.pvalues[c])} for c in X.columns}
    out["_n_edges"], out["_n_regulators"] = int(keep.sum()), int(D.shape[1])
    return out


def main() -> None:
    meta = json.loads((CCV / "atlas_cellcycle_viability.json").read_text())
    e = pd.read_csv(ROOT / "data/census/census_master_edges.csv.gz",
                    usecols=["regulator_ensg", "target", "target_ensg", "kind", "baseMean_Rest",
                             "lfc_Rest", "se_Rest", "lfc_Stim48", "se_Stim48", "is_self"])
    e = e[~e.is_self.astype(bool)].copy()
    assert len(e) == 83_489 and int((e.kind == "rev").sum()) == 4_379
    e["is_rev"] = (e.kind == "rev").astype(int)

    g = pd.read_csv(CCV / "ntc_gene_stats.csv.gz")
    expr = g.groupby(["gene_ensg", "state"]).mean_log1p.mean().unstack("state")
    e["expr_rest"] = e.target_ensg.map(expr["Rest"])
    e["expr_48h"] = e.target_ensg.map(expr["Stim48hr"])
    e["log10_baseMean"] = np.log10(e.baseMean_Rest)
    assert e.expr_rest.notna().mean() > MIN_EXPR_COVERAGE, e.expr_rest.notna().mean()
    rho_chk = spearman(e.expr_rest.to_numpy(float), e.log10_baseMean.to_numpy(float))
    assert rho_chk["rho"] > MIN_RHO_EXPR_CHECK, rho_chk

    # ---- edge level: deciles of target expression, observed vs regulator-expected reversals
    e["reg_rate"] = e.groupby("regulator_ensg").is_rev.transform("mean")
    d = e.dropna(subset=["expr_rest"]).copy()
    d["decile"] = pd.qcut(d.expr_rest.rank(method="first"), 10, labels=False) + 1
    dec = d.groupby("decile").agg(n_edges=("is_rev", "size"), n_rev=("is_rev", "sum"),
                                  expected=("reg_rate", "sum"),
                                  expr_median=("expr_rest", "median"))
    dec["rate"] = dec.n_rev / dec.n_edges
    dec["obs_over_expected"] = dec.n_rev / dec.expected
    trend = spearman(dec.index.to_numpy(float), dec.obs_over_expected.to_numpy(float))
    # why: resolving two effects of opposite sign needs power. Per decile, the weaker endpoint
    # |log2FC| and its standard error, for reversals and for stable edges
    d["weak_abs"] = np.minimum(d.lfc_Rest.abs(), d.lfc_Stim48.abs())
    d["se_max"] = np.maximum(d.se_Rest, d.se_Stim48)
    power = d.groupby(["decile", "is_rev"]).agg(median_weaker_abs_lfc=("weak_abs", "median"),
                                                median_larger_se=("se_max", "median")).unstack("is_rev")
    power.columns = [f"{a}_{'rev' if r else 'stable'}" for a, r in power.columns]

    # logistic with regulator fixed effects
    sig = set(meta["S_mapped"]) | set(meta["G2M_mapped"])
    d["cc_target"] = d.target.isin(sig).astype(float)
    zs = lambda s: (s - s.mean()) / s.std(ddof=1)                       # noqa: E731
    X1 = pd.DataFrame({"expr_rest": zs(d.expr_rest)})
    X2 = pd.DataFrame({"log10_baseMean": zs(d.log10_baseMean)}).dropna()    # 74 edges lack it
    keep2 = X2.index
    X3 = pd.DataFrame({"expr_rest": zs(d.expr_rest), "expr_48h": zs(d.expr_48h)}).dropna()
    keep3 = X3.index
    X4 = pd.DataFrame({"cc_target": d.cc_target})
    grp = d.regulator_ensg.to_numpy()
    edge = {
        "deciles": dec.reset_index().to_dict(orient="records"),
        "decile_trend_obs_over_expected": trend,
        "deciles_power": power.reset_index().to_dict(orient="records"),
        "spearman_atlas_expression_vs_census_baseMean": rho_chk,
        "clogit_expr_rest": clogit(d.is_rev.to_numpy(), X1, grp),
        "clogit_census_baseMean": clogit(d.loc[keep2, "is_rev"].to_numpy(), X2,
                                         d.loc[keep2, "regulator_ensg"].to_numpy()),
        "clogit_expr_rest_and_48h": clogit(d.loc[keep3, "is_rev"].to_numpy(), X3,
                                           d.loc[keep3, "regulator_ensg"].to_numpy()),
        "cellcycle_targets": {"n_edges_onto_signature_genes": int(d.cc_target.sum()),
                              "n_rev_onto_signature_genes": int(d.loc[d.cc_target == 1, "is_rev"].sum()),
                              "rate_signature": float(d.loc[d.cc_target == 1, "is_rev"].mean()),
                              "rate_other": float(d.loc[d.cc_target == 0, "is_rev"].mean()),
                              "clogit": clogit(d.is_rev.to_numpy(), X4, grp)},
    }

    # ---- regulator level: depth and depth-matched phase together
    T = pd.read_csv(REV / "proliferation_viability.per_regulator.csv").set_index("regulator_ensg")
    assert len(T) == 617
    y = T.burden.to_numpy(float)
    deg = T.log10_out_degree.to_numpy(float)
    reg = {}
    for c in ("depth_shift_Rest", "depth_shift_Stim48hr", "prolif_Rest", "prolif_Stim48hr",
              "naive_nonG1_shift_Rest", "naive_nonG1_shift_Stim48hr"):
        x = T[c].to_numpy(float)
        reg[c] = {"spearman_with_burden": spearman(x, y),
                  "partial_on_out_degree": partial_spearman(x, y, deg)}
    # how much of the naive phase shift is depth, and how much the depth-matched index keeps
    coupling = {st: {"naive_phase_vs_depth": spearman(T[f"naive_nonG1_shift_{st}"].to_numpy(float),
                                                      T[f"depth_shift_{st}"].to_numpy(float)),
                     "depth_matched_phase_vs_depth": spearman(T[f"prolif_{st}"].to_numpy(float),
                                                              T[f"depth_shift_{st}"].to_numpy(float))}
                for st in ("Rest", "Stim48hr")}
    cols = ["log10_out_degree", "depth_shift_Rest", "depth_shift_Stim48hr", "prolif_Rest",
            "prolif_Stim48hr"]
    M = T.dropna(subset=cols)
    dropped_constant = [c for c in cols if not M[c].std(ddof=1) > 0]   # never in real data
    cols = [c for c in cols if c not in dropped_constant]
    model = PV.rank_model(M, cols, ["log10_out_degree"])
    model["dropped_constant"] = dropped_constant
    # depth at 48 h is largely an activation readout (activated cells carry more RNA), so the same
    # model is also shown with the activation score in the base
    Ma = M.dropna(subset=["act_score_Stim48hr"])
    model_act = PV.rank_model(Ma, cols + ["act_score_Stim48hr"], ["log10_out_degree", "act_score_Stim48hr"])
    collinear = {f"{a}__{b}": spearman(T[a].to_numpy(float), T[b].to_numpy(float))
                 for a, b in (("depth_shift_Stim48hr", "act_score_Stim48hr"),
                              ("depth_shift_Rest", "act_score_Stim48hr"),
                              ("prolif_Stim48hr", "act_score_Stim48hr"),
                              ("depth_shift_Stim48hr", "recovery"))}

    out = {"_what": "reversal prevalence against target expression, UMI depth and cell-cycle state",
           "edge_level": edge, "regulator_level": reg, "depth_phase_coupling": coupling,
           "joint_model_rank_ols": model, "joint_model_rank_ols_with_activation": model_act,
           "collinearity_spearman": collinear}
    (REV / "reversal_covariates_b3.json").write_text(json.dumps(out, indent=1, default=float))
    print(dec[["n_edges", "n_rev", "rate", "obs_over_expected", "expr_median"]].round(4).to_string())
    print("trend", trend)
    for k in ("clogit_expr_rest", "clogit_census_baseMean", "clogit_expr_rest_and_48h"):
        print(k, edge[k])
    print("cc targets", edge["cellcycle_targets"])
    for k, v in reg.items():
        print(k, round(v["spearman_with_burden"]["rho"], 3), f"{v['spearman_with_burden']['p']:.1e}",
              "partial", round(v["partial_on_out_degree"]["rho"], 3), f"{v['partial_on_out_degree']['p']:.1e}")
    print("coupling", json.dumps(coupling))
    print("model", json.dumps(model, indent=1))


if __name__ == "__main__":
    main()
