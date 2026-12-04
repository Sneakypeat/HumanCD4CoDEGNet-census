#!/usr/bin/env python3
"""A12: validate the clustered-uncertainty machinery on simulations with known dependence.

Drives the real functions of the two scripts it checks:
  reversal_covariates_b3.fe_logit_clustered   GLM with one intercept per regulator, standard errors
                                              model-based, clustered by regulator, by target, two-way
  decomposition_calibration.row_boot_expected the published within-stratum row bootstrap
  decomposition_calibration.boot_weights / standardised_expected / guide_product_weights
                                              the cluster bootstraps added for A12

First, the sandwiches that fe_logit_clustered computes from one fit must equal statsmodels'
own GLM.fit(cov_type="cluster") path, one-way and two-way.

Truth is the Monte Carlo SD of the estimate over independently simulated datasets. A valid
interval method has a standard error close to that SD. The checks:

  GLM, independent edges         all four SEs within 20% of the Monte Carlo SD and of each other
  GLM, target random intercepts  model-based SE well below the Monte Carlo SD (ratio < 0.75);
      plus regulator random      two-way clustered SE within 25% of it, and wider than the
      slopes                     model-based SE in nearly every dataset
  agreement, independent rows    cluster and row bootstrap SEs within 20% of the Monte Carlo SD
  agreement, cluster intercepts  row bootstrap SE well below the Monte Carlo SD (ratio < 0.75);
                                 cluster bootstrap SE within 25% of it and at least 1.3 times
                                 the row bootstrap SE
  agreement, shared guides       guides reused across pairs carry the dependence: the pair
                                 bootstrap understates, and the guide product-weight bootstrap
                                 is at least as wide and not below 85% of the Monte Carlo SD

Writes data/revision/clustered_uncertainty_simulation.json.
Run:  python3 scripts/revision/test_clustered_uncertainty.py
"""
from __future__ import annotations

import importlib.util
import json
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
OUT = ROOT / "data/revision/clustered_uncertainty_simulation.json"


def _load(name: str):
    spec = importlib.util.spec_from_file_location(name, HERE / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


B3 = _load("reversal_covariates_b3")
DC = _load("decomposition_calibration")
N_REP = 120
RESULTS: dict = {}


# ------------------------------------------------------------------ GLM with regulator intercepts
def _sim_edges(rng: np.random.Generator, correlated: bool, n_reg: int = 40, n_tgt: int = 300,
               per_reg: int = 120, beta: float = 0.3) -> pd.DataFrame:
    x = rng.normal(size=n_tgt)                                   # a target property (expression)
    u = rng.normal(scale=1.0, size=n_tgt) if correlated else np.zeros(n_tgt)    # target effect
    a = rng.normal(-2.0, 0.5, size=n_reg)
    s = rng.normal(scale=0.4, size=n_reg) if correlated else np.zeros(n_reg)    # regulator slope
    reg = np.repeat(np.arange(n_reg), per_reg)
    tgt = np.concatenate([rng.choice(n_tgt, per_reg, replace=False) for _ in range(n_reg)])
    eta = a[reg] + (beta + s[reg]) * x[tgt] + u[tgt]
    y = (rng.random(len(eta)) < 1 / (1 + np.exp(-eta))).astype(int)
    return pd.DataFrame({"y": y, "x": x[tgt], "reg": reg, "tgt": tgt})


def _glm_scenario(correlated: bool, seed: int) -> dict:
    rng = np.random.default_rng(seed)
    est, se = [], {k: [] for k in ("model_based", "cluster_regulator", "cluster_target", "cluster_two_way")}
    for _ in range(N_REP):
        df = _sim_edges(rng, correlated)
        X = pd.DataFrame({"x": (df.x - df.x.mean()) / df.x.std(ddof=1)})
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            m = B3.fe_logit_clustered(df.y.to_numpy(), X, df.reg.to_numpy(), df.tgt.to_numpy())
        est.append(np.log(m["x"]["odds_ratio"]))
        for k in se:
            se[k].append(m["x"][k]["se_log_or"])
    mc = float(np.std(est, ddof=1))
    res = {"monte_carlo_sd": mc, "n_datasets": N_REP,
           "mean_se_over_mc_sd": {k: float(np.mean(v) / mc) for k, v in se.items()},
           "share_two_way_wider_than_model_based": float(np.mean(np.array(se["cluster_two_way"]) >
                                                                 np.array(se["model_based"])))}
    RESULTS[f"glm_{'correlated' if correlated else 'independent'}"] = res
    return res


def test_sandwich_equals_statsmodels_fit_path():
    """fe_logit_clustered computes the sandwiches from one fit; they must equal statsmodels'
    own fit(cov_type="cluster") for one-way and two-way clustering."""
    import statsmodels.api as sm
    df = _sim_edges(np.random.default_rng(7), True)
    X = pd.DataFrame({"x": (df.x - df.x.mean()) / df.x.std(ddof=1)})
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        m = B3.fe_logit_clustered(df.y.to_numpy(), X, df.reg.to_numpy(), df.tgt.to_numpy())
        yk, Xf, keep, _ = B3._fe_design(df.y.to_numpy(), X, df.reg.to_numpy())
        reg = pd.factorize(df.reg[keep])[0]
        tgt = pd.factorize(df.tgt[keep])[0]
        mod = sm.GLM(yk, Xf, family=sm.families.Binomial())
        ref = {"model_based": mod.fit(),
               "cluster_regulator": mod.fit(cov_type="cluster", cov_kwds={"groups": reg}),
               "cluster_target": mod.fit(cov_type="cluster", cov_kwds={"groups": tgt}),
               "cluster_two_way": mod.fit(cov_type="cluster", cov_kwds={"groups": np.column_stack([reg, tgt])})}
    for k, f in ref.items():
        assert np.isclose(m["x"][k]["se_log_or"], f.bse["x"], rtol=1e-8), (k, m["x"][k]["se_log_or"], f.bse["x"])
        assert np.isclose(m["x"][k]["p"], f.pvalues["x"], rtol=1e-6), k
        assert np.allclose(np.log(m["x"][k]["ci"]), f.conf_int().loc["x"].to_numpy(), rtol=1e-8), k


def test_glm_independent_edges():
    r = _glm_scenario(False, 101)
    for k, v in r["mean_se_over_mc_sd"].items():
        assert 0.8 < v < 1.2, f"{k}: SE/MC SD {v:.3f} outside 0.8-1.2 with independent edges"


def test_glm_correlated_edges():
    r = _glm_scenario(True, 202)
    q = r["mean_se_over_mc_sd"]
    assert q["model_based"] < 0.75, f"model-based SE/MC SD {q['model_based']:.3f}: dependence not induced"
    assert 0.75 < q["cluster_two_way"] < 1.25, f"two-way SE/MC SD {q['cluster_two_way']:.3f}"
    assert q["cluster_target"] > q["model_based"] and q["cluster_regulator"] > q["model_based"]
    assert r["share_two_way_wider_than_model_based"] > 0.95


# ------------------------------------------------------------------ standardised agreement rate
N_REV = np.array([60.0, 150, 250, 300, 200, 100])               # reversal stratum sizes, fixed
MU = np.array([-0.5, 0.3, 0.8, 1.0, 0.9, 0.6])                  # control logit by stratum


def _sim_controls(rng, n_clu: int, rows: int, sd_cluster: float, guides: np.ndarray | None = None,
                  guide_eff: np.ndarray | None = None) -> pd.DataFrame:
    clu = np.repeat(np.arange(n_clu), rows)
    st = rng.integers(0, len(MU), size=len(clu))
    v = rng.normal(scale=sd_cluster, size=n_clu)[clu]
    if guides is not None:
        v = v + guide_eff[guides[clu, 0]] + guide_eff[guides[clu, 1]]
    p = 1 / (1 + np.exp(-(MU[st] + v)))
    return pd.DataFrame({"clu": clu, "st": st, "agree": (rng.random(len(clu)) < p).astype(int)})


def _point_and_boots(df: pd.DataFrame, rng: np.random.Generator, guides: np.ndarray | None = None) -> dict:
    strata = pd.MultiIndex.from_arrays([np.arange(len(MU)), np.zeros(len(MU), int)])
    stratum = pd.MultiIndex.from_arrays([df.st.to_numpy(), np.zeros(len(df), int)])
    clusters = pd.Index(np.arange(df.clu.max() + 1))
    K, N = DC.stratum_counts(df.clu, stratum, df.agree.to_numpy(), clusters, strata)
    point = float(DC.standardised_expected(K.sum(0), N.sum(0), N_REV))
    size_rev = pd.Series(N_REV, index=strata)
    Cg = {s: g.agree.to_numpy() for s, g in df.groupby([df.st, np.zeros(len(df), int)])}
    row = np.std(DC.row_boot_expected(size_rev, Cg, rng), ddof=1)
    W = DC.boot_weights(len(clusters), rng)
    e = DC.standardised_expected(W @ K, W @ N, N_REV)
    out = {"point": point, "row_se": float(row), "cluster_se": float(np.nanstd(e, ddof=1))}
    if guides is not None:
        Wg = DC.guide_product_weights(guides[:, 0], guides[:, 1], rng)
        out["guide_se"] = float(np.nanstd(DC.standardised_expected(Wg @ K, Wg @ N, N_REV), ddof=1))
    return out


def _agreement_scenario(label: str, sd_cluster: float, seed: int, n_rep: int = 60, shared_guides: bool = False) -> dict:
    rng = np.random.default_rng(seed)
    n_clu, rows = 100, 50
    rec = []
    for _ in range(n_rep):
        guides = guide_eff = None
        if shared_guides:      # 100 pairs drawn from 45 guides, as the CAL map reuses guides
            guides = np.stack([rng.choice(45, 2, replace=False) for _ in range(n_clu)])
            guide_eff = rng.normal(scale=0.6, size=45)
        rec.append(_point_and_boots(_sim_controls(rng, n_clu, rows, sd_cluster, guides, guide_eff), rng, guides))
    mc = float(np.std([r["point"] for r in rec], ddof=1))
    res = {"monte_carlo_sd": mc, "n_datasets": n_rep,
           "mean_se_over_mc_sd": {k: float(np.mean([r[k] for r in rec]) / mc)
                                  for k in rec[0] if k.endswith("_se")}}
    res["cluster_over_row_se"] = float(np.mean([r["cluster_se"] / r["row_se"] for r in rec]))
    RESULTS[f"agreement_{label}"] = res
    return res


def test_agreement_independent_rows():
    r = _agreement_scenario("independent", 0.0, 303)
    q = r["mean_se_over_mc_sd"]
    assert 0.8 < q["row_se"] < 1.2 and 0.8 < q["cluster_se"] < 1.2, q
    assert 0.85 < r["cluster_over_row_se"] < 1.15, r["cluster_over_row_se"]


def test_agreement_cluster_correlated():
    r = _agreement_scenario("cluster_correlated", 1.0, 404)
    q = r["mean_se_over_mc_sd"]
    assert q["row_se"] < 0.75, f"row SE/MC SD {q['row_se']:.3f}: dependence not induced"
    assert 0.75 < q["cluster_se"] < 1.25, f"cluster SE/MC SD {q['cluster_se']:.3f}"
    assert r["cluster_over_row_se"] > 1.3, r["cluster_over_row_se"]


def test_agreement_shared_guides():
    r = _agreement_scenario("shared_guides", 0.0, 505, shared_guides=True)
    q = r["mean_se_over_mc_sd"]
    assert q["cluster_se"] < 0.9, f"pair SE/MC SD {q['cluster_se']:.3f}: guide sharing not induced"
    assert q["guide_se"] >= q["cluster_se"] and q["guide_se"] > 0.85, q


def main() -> None:
    tests = [test_sandwich_equals_statsmodels_fit_path,
             test_glm_independent_edges, test_glm_correlated_edges, test_agreement_independent_rows,
             test_agreement_cluster_correlated, test_agreement_shared_guides]
    failed = 0
    for t in tests:
        try:
            t()
            print(f"PASS {t.__name__}")
        except Exception as exc:                   # report every failure, then exit non-zero
            failed += 1
            print(f"FAIL {t.__name__}: {type(exc).__name__}: {exc}")
    RESULTS["_passed"] = f"{len(tests) - failed}/{len(tests)}"
    OUT.write_text(json.dumps(RESULTS, indent=1))
    print(json.dumps(RESULTS, indent=1))
    print(f"{len(tests) - failed}/{len(tests)} passed")
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
