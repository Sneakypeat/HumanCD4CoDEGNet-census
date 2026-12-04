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

A12 (--clustered). The edge-level model is a binomial GLM with a separate intercept for each
regulator and model-based covariance; it is not conditional logistic regression, and its
intervals treat edges as independent. The published deciles are edge-weighted. With --clustered
the script reproduces the stored edge-level outputs (asserted), then refits the same GLMs with
standard errors clustered by regulator, by target and two-way, builds the expression trend on
target-level bins next to the edge-weighted one, and attaches regulator-bootstrap intervals to
both. It writes data/revision/reversal_covariates_b3_clustered.json and leaves
reversal_covariates_b3.json untouched. Without the flag the script behaves exactly as before.
"""
from __future__ import annotations

import argparse
import gc
import importlib.util
import json
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
import statsmodels.stats.sandwich_covariance as SW
from scipy import sparse, stats

ROOT = Path(__file__).resolve().parents[2]
_spec = importlib.util.spec_from_file_location("pv", Path(__file__).with_name("proliferation_viability.py"))
PV = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(PV)
REV = ROOT / "data/revision"
CCV = REV / "cellcycle_viability"
MIN_EXPR_COVERAGE = 0.98   # census targets with a control-cell expression value
MIN_RHO_EXPR_CHECK = 0.7   # atlas control-cell expression vs census baseMean
SEED = 20261124            # A12 bootstraps: the seed and draw count of decomposition_calibration.py
N_BOOT = 2000
MAX_REL_DIFF_REPRO = 1e-6  # stored vs recomputed edge-level outputs (BLAS thread count moves last bits)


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


def _fe_design(y: np.ndarray, X: pd.DataFrame, groups: np.ndarray):
    """Design shared by clogit() and fe_logit_clustered(): the covariates plus one dummy
    intercept per regulator, after dropping regulators with no reversal (or only reversals)."""
    y = pd.Series(y, index=X.index)
    g = pd.Series(groups, index=X.index)
    k = y.groupby(g).transform("sum")
    n = y.groupby(g).transform("size")
    keep = (k > 0) & (k < n)
    D = pd.get_dummies(g[keep], dtype=float)
    return y[keep], pd.concat([X[keep], D], axis=1), keep, int(D.shape[1])


def clogit(y: np.ndarray, X: pd.DataFrame, groups: np.ndarray) -> dict:
    """Logistic regression with one intercept per regulator (fixed effects), so each covariate
    is compared only among a regulator's own edges. statsmodels' ConditionalLogit recurses over
    group size and overflows on regulators with thousands of edges; regulators with no reversal
    (or only reversals) carry no within-regulator information and are dropped, as a conditional
    likelihood would drop them.

    A12: despite its name this is not conditional logistic regression. It is a binomial GLM with
    a separate intercept for each regulator and model-based (inverse-information) covariance,
    which treats edges as independent. The name and its output keys stay because the published
    numbers are read from them; fe_logit_clustered() refits the same model with clustered
    standard errors."""
    yk, Xf, keep, n_reg = _fe_design(y, X, groups)
    f = sm.GLM(yk, Xf, family=sm.families.Binomial()).fit()
    ci = f.conf_int()
    out = {c: {"or_per_sd": float(np.exp(f.params[c])),
               "ci": [float(np.exp(ci.loc[c, 0])), float(np.exp(ci.loc[c, 1]))],
               "p": float(f.pvalues[c])} for c in X.columns}
    out["_n_edges"], out["_n_regulators"] = int(keep.sum()), n_reg
    del f, Xf      # statsmodels results sit in reference cycles; without collection the four
    gc.collect()   # fits hold over 6 GiB, the local memory cap. Results are unchanged.
    return out


def fe_logit_clustered(y: np.ndarray, X: pd.DataFrame, groups: np.ndarray, targets: np.ndarray) -> dict:
    """A12. The model of clogit() (same design, same dropped regulators) fitted with four
    covariance estimators for its coefficients:

      model_based        inverse information, as clogit(); edges treated as independent
      cluster_regulator  sandwich clustered by regulator (primary: edges of one regulator share a
                         perturbation and a cell population, the manuscript's inferential unit)
      cluster_target     sandwich clustered by target (sensitivity: the covariate is a target
                         property, and a target's edges share its expression and detection)
      cluster_two_way    regulator and target together (Cameron, Gelbach and Miller 2011):
                         V_regulator + V_target - V_edge, statsmodels cov_cluster_2groups

    The model is fitted once; the sandwiches are computed from that fit with the functions that
    statsmodels' fit(cov_type="cluster") calls (sandwich_covariance.cov_cluster and
    cov_cluster_2groups, default small-sample factor G/(G-1) x (N-1)/(N-K)), from the GLM
    score_obs and Hessian; refitting per estimator exceeded the 6 GiB local memory cap. With an
    intercept per regulator in the model, each regulator's dummy score sums to zero at the
    estimate, so the regulator-clustered variance of a covariate is that of the
    within-regulator comparison. Intervals are Wald intervals on the log-odds scale (normal
    reference, as statsmodels' GLM default), exponentiated."""
    yk, Xf, keep, n_reg = _fe_design(y, X, groups)
    reg = pd.factorize(pd.Series(groups, index=X.index)[keep])[0]
    tgt = pd.factorize(pd.Series(targets, index=X.index)[keep])[0]
    f = sm.GLM(yk, Xf, family=sm.families.Binomial()).fit()
    j = [Xf.columns.get_loc(c) for c in X.columns]
    covs = {"model_based": np.asarray(f.cov_params())[np.ix_(j, j)],
            "cluster_regulator": SW.cov_cluster(f, reg)[np.ix_(j, j)],
            "cluster_target": SW.cov_cluster(f, tgt)[np.ix_(j, j)],
            "cluster_two_way": SW.cov_cluster_2groups(f, np.column_stack([reg, tgt]))[0][np.ix_(j, j)]}
    b = f.params.to_numpy()[j]
    z95 = stats.norm.ppf(0.975)
    out: dict = {c: {"odds_ratio": float(np.exp(b[i]))} for i, c in enumerate(X.columns)}
    for name, V in covs.items():
        for i, c in enumerate(X.columns):
            se = float(np.sqrt(V[i, i])) if V[i, i] > 0 else float("nan")
            assert np.isfinite(se) and se > 0, f"{name} covariance is not positive for {c}: {V[i, i]}"
            out[c][name] = {"se_log_or": se, "ci": [float(np.exp(b[i] - z95 * se)), float(np.exp(b[i] + z95 * se))],
                            "p": float(2 * stats.norm.sf(abs(b[i]) / se))}
    for c in X.columns:
        base = out[c]["model_based"]["se_log_or"]
        out[c]["se_ratio_vs_model_based"] = {k: out[c][k]["se_log_or"] / base for k in covs if k != "model_based"}
    out["_n_edges"], out["_n_regulators"], out["_n_targets"] = int(keep.sum()), n_reg, int(tgt.max() + 1)
    del f, Xf
    gc.collect()
    return out


def boot_weights(n_clusters: int, rng: np.random.Generator) -> np.ndarray:
    """N_BOOT x n_clusters multinomial counts: clusters drawn with replacement, as
    decomposition_calibration.cluster_ci draws regulators."""
    pick = rng.integers(0, n_clusters, size=(N_BOOT, n_clusters))
    return np.stack([np.bincount(p, minlength=n_clusters) for p in pick]).astype(float)


def _pct(x: np.ndarray) -> list[float]:
    x = np.asarray(x, float)
    return [float(v) for v in np.percentile(x[np.isfinite(x)], [2.5, 97.5])]


def regulator_bootstrap_bins(d: pd.DataFrame, bin_col: str, target_weighted: bool) -> dict:
    """A12. Resample regulators with all their edges (N_BOOT draws, fresh generator from SEED),
    bins held at their full-data definition. 95% percentile intervals for each bin's pooled edge
    rate and observed/expected ratio, for the highest minus the lowest bin, and, when every
    target sits in one bin, for the target-weighted rate (mean over targets of each target's
    reversal fraction; a target absent from a replicate drops out of that replicate's mean)."""
    rng = np.random.default_rng(SEED)
    r, _ = pd.factorize(d.regulator_ensg)
    R, b = int(r.max() + 1), d[bin_col].to_numpy(int) - 1
    nb = int(b.max() + 1)
    N, K, E = (np.zeros((R, nb)) for _ in range(3))
    np.add.at(N, (r, b), 1.0)
    np.add.at(K, (r, b), d.is_rev.to_numpy(float))
    np.add.at(E, (r, b), d.reg_rate.to_numpy(float))
    W = boot_weights(R, rng)
    rate, oe = (W @ K) / (W @ N), (W @ K) / (W @ E)
    out = {"n_regulators": R, "n_boot": N_BOOT,
           "rate_ci": [_pct(rate[:, i]) for i in range(nb)],
           "obs_over_expected_ci": [_pct(oe[:, i]) for i in range(nb)],
           "rate_highest_minus_lowest_ci": _pct(rate[:, -1] - rate[:, 0]),
           "obs_over_expected_highest_minus_lowest_ci": _pct(oe[:, -1] - oe[:, 0]),
           "share_of_replicates_highest_rate_above_lowest": float((rate[:, -1] > rate[:, 0]).mean())}
    if target_weighted:
        t, _ = pd.factorize(d.target_ensg)
        tb = pd.Series(b).groupby(t).agg(["min", "max"])
        assert (tb["min"] == tb["max"]).all(), "a target straddles two bins"
        Nt = sparse.csc_matrix((np.ones(len(d)), (r, t)), shape=(R, t.max() + 1))
        Kt = sparse.csc_matrix((d.is_rev.to_numpy(float), (r, t)), shape=(R, t.max() + 1))
        tw = np.empty((N_BOOT, nb))
        for i in range(nb):
            cols = np.flatnonzero(tb["min"].to_numpy() == i)
            wn, wk = (Nt[:, cols].T @ W.T).T, (Kt[:, cols].T @ W.T).T
            with np.errstate(invalid="ignore", divide="ignore"):
                tw[:, i] = np.nanmean(np.where(wn > 0, wk / wn, np.nan), axis=1)
        out["target_weighted_rate_ci"] = [_pct(tw[:, i]) for i in range(nb)]
        out["target_weighted_rate_highest_minus_lowest_ci"] = _pct(tw[:, -1] - tw[:, 0])
    return out


def expression_bins(d: pd.DataFrame) -> dict:
    """A12. The published deciles (column `decile`) are edge-weighted: equal numbers of edges,
    so a target enters once per edge, highly connected targets fill the upper deciles, and one
    target's edges can straddle a boundary. Target-level bins split the distinct targets into
    tenths of resting expression (rank, ties broken by order as before), so each target counts
    once in defining the bins. Per bin: the pooled edge rate and observed over regulator-
    expected reversals as before, plus the target-weighted rate (mean over targets of each
    target's reversal fraction), in which each target also counts once in the rate."""
    agg = dict(n_edges=("is_rev", "size"), n_rev=("is_rev", "sum"), expected=("reg_rate", "sum"),
               n_targets=("target_ensg", "nunique"))
    ew = d.groupby("decile").agg(**agg, expr_median=("expr_rest", "median"))
    t = d.groupby("target_ensg").agg(expr_rest=("expr_rest", "first"), n_edges=("is_rev", "size"),
                                     n_rev=("is_rev", "sum"), expected=("reg_rate", "sum"))
    assert (d.groupby("target_ensg").expr_rest.nunique() == 1).all()
    t["target_decile"] = pd.qcut(t.expr_rest.rank(method="first"), 10, labels=False) + 1
    t["rev_fraction"] = t.n_rev / t.n_edges
    d = d.assign(target_decile=d.target_ensg.map(t.target_decile))
    tl = t.groupby("target_decile").agg(n_targets=("n_edges", "size"), n_edges=("n_edges", "sum"),
                                        n_rev=("n_rev", "sum"), expected=("expected", "sum"),
                                        expr_median=("expr_rest", "median"),
                                        target_weighted_rate=("rev_fraction", "mean"),
                                        share_targets_with_reversal=("n_rev", lambda s: float((s > 0).mean())))
    res = {}
    for name, tab, col, tw in (("edge_weighted_deciles_published", ew, "decile", False),
                               ("target_level_deciles", tl, "target_decile", True)):
        tab = tab.copy()
        tab["rate"] = tab.n_rev / tab.n_edges
        tab["obs_over_expected"] = tab.n_rev / tab.expected
        boot = regulator_bootstrap_bins(d, col, tw)
        for k in ("rate_ci", "obs_over_expected_ci") + (("target_weighted_rate_ci",) if tw else ()):
            tab[k] = pd.Series(boot.pop(k), index=tab.index, dtype=object)
        res[name] = {"bins": tab.reset_index().to_dict(orient="records"),
                     "trend_obs_over_expected": spearman(tab.index.to_numpy(float), tab.obs_over_expected.to_numpy(float)),
                     "trend_rate": spearman(tab.index.to_numpy(float), tab.rate.to_numpy(float)),
                     "regulator_bootstrap": boot}
        if tw:
            res[name]["trend_target_weighted_rate"] = spearman(tab.index.to_numpy(float),
                                                               tab.target_weighted_rate.to_numpy(float))
    res["n_distinct_targets"] = int(len(t))
    return res


def _max_rel_diff(a, b, path: str = "") -> float:
    """Largest relative difference between two JSON-like trees; raises if their shapes differ."""
    if isinstance(a, dict):
        assert isinstance(b, dict) and a.keys() == b.keys(), f"keys differ at {path}"
        return max([_max_rel_diff(a[k], b[k], f"{path}/{k}") for k in a] or [0.0])
    if isinstance(a, list):
        assert isinstance(b, list) and len(a) == len(b), f"length differs at {path}"
        return max([_max_rel_diff(x, y, f"{path}[{i}]") for i, (x, y) in enumerate(zip(a, b))] or [0.0])
    if isinstance(a, (int, float)) and isinstance(b, (int, float)):
        if a == b:
            return 0.0
        return abs(a - b) / max(abs(a), abs(b))
    assert a == b, f"value differs at {path}: {a!r} vs {b!r}"
    return 0.0


def main(clustered: bool = False) -> None:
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

    if clustered:   # A12: reproduce the stored edge level, then add clustered uncertainty
        stored = json.loads((REV / "reversal_covariates_b3.json").read_text())["edge_level"]
        repro = _max_rel_diff(json.loads(json.dumps(edge, default=float)), stored)
        assert repro < MAX_REL_DIFF_REPRO, f"edge-level outputs no longer reproduce: max rel diff {repro}"
        gc.collect()
        fits = {"expr_rest": (d.index, X1, "clogit_expr_rest"),
                "census_baseMean": (keep2, X2, "clogit_census_baseMean"),
                "expr_rest_and_48h": (keep3, X3, "clogit_expr_rest_and_48h"),
                "cc_target": (d.index, X4, None)}
        models = {}
        for name, (idx, X, old_key) in fits.items():
            m = fe_logit_clustered(d.loc[idx, "is_rev"].to_numpy(), X, d.loc[idx, "regulator_ensg"].to_numpy(),
                                   d.loc[idx, "target_ensg"].to_numpy())
            old = edge[old_key] if old_key else edge["cellcycle_targets"]["clogit"]
            for c in X.columns:      # model-based column must be the published fit
                assert np.isclose(m[c]["odds_ratio"], old[c]["or_per_sd"], rtol=1e-8)
                assert np.allclose(m[c]["model_based"]["ci"], old[c]["ci"], rtol=1e-8)
            assert m["_n_edges"] == old["_n_edges"] and m["_n_regulators"] == old["_n_regulators"]
            models[name] = m
        res = {"_what": "A12: clustered uncertainty for the edge-level target-expression and cell-cycle-target models",
               "_estimator": ("binomial GLM with a separate intercept for each regulator (regulators with no or only "
                              "reversals dropped); not conditional logistic regression. Odds ratios per SD of the "
                              "covariate (cc_target: edges onto S/G2M signature genes against other edges). "
                              "Covariances: model_based (published), cluster_regulator (primary), cluster_target, "
                              "cluster_two_way (Cameron-Gelbach-Miller, statsmodels cov_cluster_2groups)."),
               "_reproduced_stored_edge_level_max_rel_diff": repro,
               "models": models, "expression_bins": expression_bins(d)}
        (REV / "reversal_covariates_b3_clustered.json").write_text(json.dumps(res, indent=1, default=float))
        for name, m in models.items():
            for c in [k for k in m if not k.startswith("_")]:
                print(name, c, f"OR {m[c]['odds_ratio']:.4f}",
                      {k: [round(v, 4) for v in m[c][k]["ci"]] for k in ("model_based", "cluster_regulator",
                                                                          "cluster_target", "cluster_two_way")},
                      {k: round(v, 3) for k, v in m[c]["se_ratio_vs_model_based"].items()})
        for name in ("edge_weighted_deciles_published", "target_level_deciles"):
            eb = res["expression_bins"][name]
            print(name, pd.DataFrame(eb["bins"]).drop(columns=["expected"]).round(4).to_string())
            print(" trend o/e", eb["trend_obs_over_expected"], "boot", eb["regulator_bootstrap"])
        print("repro max rel diff", repro)
        return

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
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--clustered", action="store_true",
                    help="A12: verify the stored edge-level outputs, add clustered uncertainty and write "
                         "reversal_covariates_b3_clustered.json (the original JSON is not rewritten)")
    main(clustered=ap.parse_args().clustered)
