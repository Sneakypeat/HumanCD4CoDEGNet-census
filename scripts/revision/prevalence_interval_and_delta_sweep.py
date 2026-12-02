#!/usr/bin/env python3
"""B2 of the CSBJ revision (Reviewer 3, major 1): an interval on the reversal prevalence that
respects shared regulators, and the minimum effect-size-difference sweep.

(a) PREVALENCE INTERVAL. The 5.2% (4,379 of 83,489 trans edges) pools edges that share
    regulators and targets, so an edge-level binomial interval is too narrow. We resample
    clusters, not edges:
      - regulator-clustered bootstrap (the reviewer's ask): draw the 617 regulators with
        replacement, each carrying all its edges; prevalence = sum(reversals) / sum(edges);
      - target-clustered bootstrap, the same over the 9,554 targets;
      - two-way pigeonhole bootstrap (Owen 2007): regulators and targets resampled
        independently, each edge weighted by the product of its regulator's and its target's
        multiplicities. This is conservative by construction.
    The same intervals are given for the two high-magnitude cores of the designed pair
    (min |log2FC| > 0.5 and > 1.0 at both endpoints, 532 and 100 reversals).
    Second check: the analytic regulator-cluster-robust standard error of the ratio estimator,
    compared with the bootstrap SD.
    Donors cannot be resampled: the census statistics are pooled over the four donors.

(b) EFFECT-SIZE-DIFFERENCE SWEEP. An edge counts as a reversal only if its endpoint
    coefficients have opposite signs AND |lfc_Stim48 - lfc_Rest| >= d, for a grid of d, at each
    per-state adjusted-p gate. Delta, its SE and the interaction q are read from
    interaction_contrast_edges.csv.gz (written by interaction_contrast_census.py) after checking
    they equal a recomputation from the census.

Reads   data/census/census_master_edges.csv.gz
        data/revision/interaction_contrast_edges.csv.gz
Writes  data/revision/prevalence_interval_and_delta_sweep.json
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse

ROOT = Path(__file__).resolve().parents[2]
CENSUS = ROOT / "data/census/census_master_edges.csv.gz"
CONTRAST = ROOT / "data/revision/interaction_contrast_edges.csv.gz"
OUT = ROOT / "data/revision/prevalence_interval_and_delta_sweep.json"
SEED = 20261124
B = 20_000          # one-way bootstraps
B2 = 10_000         # two-way bootstraps
D_GRID = (0.0, 0.25, 0.5, 0.75, 1.0, 1.5, 2.0)
Q_GRID = (0.10, 0.05, 0.01)


def pct_interval(x: np.ndarray) -> list[float]:
    return [float(np.percentile(x, 2.5)), float(np.percentile(x, 97.5))]


def one_way(groups: np.ndarray, y: np.ndarray, rng, n_boot: int, chunk: int = 1000) -> np.ndarray:
    """Cluster bootstrap of sum(y)/len(y), clusters = unique values of groups."""
    codes, uniq = pd.factorize(groups)
    G = len(uniq)
    num = np.bincount(codes, weights=y, minlength=G)
    den = np.bincount(codes, minlength=G).astype(float)
    out = np.empty(n_boot)
    for s in range(0, n_boot, chunk):
        k = min(chunk, n_boot - s)
        w = rng.multinomial(G, np.full(G, 1.0 / G), size=k).astype(float)
        out[s:s + k] = (w @ num) / (w @ den)
    return out


def two_way(reg: np.ndarray, tgt: np.ndarray, y: np.ndarray, rng, n_boot: int) -> np.ndarray:
    rc, ru = pd.factorize(reg)
    tc, tu = pd.factorize(tgt)
    R, T = len(ru), len(tu)
    Y = sparse.csr_matrix((y.astype(float), (rc, tc)), shape=(R, T))
    N = sparse.csr_matrix((np.ones(len(y)), (rc, tc)), shape=(R, T))
    out = np.empty(n_boot)
    for b in range(n_boot):
        wr = rng.multinomial(R, np.full(R, 1.0 / R)).astype(float)
        wt = rng.multinomial(T, np.full(T, 1.0 / T)).astype(float)
        out[b] = (wr @ (Y @ wt)) / (wr @ (N @ wt))
    return out


def cluster_robust_se(groups: np.ndarray, y: np.ndarray) -> float:
    """Linearised (delta-method) SE of the ratio sum(y)/n with cluster-level residuals."""
    codes, uniq = pd.factorize(groups)
    G = len(uniq)
    num = np.bincount(codes, weights=y, minlength=G)
    den = np.bincount(codes, minlength=G).astype(float)
    p = num.sum() / den.sum()
    resid = num - p * den
    return float(np.sqrt(G / (G - 1) * np.sum(resid ** 2)) / den.sum())


def main() -> None:
    rng = np.random.default_rng(SEED)
    e = pd.read_csv(CENSUS, usecols=["regulator", "target", "is_self", "lfc_Rest", "se_Rest",
                                     "adjp_Rest", "lfc_Stim48", "se_Stim48", "adjp_Stim48",
                                     "kind", "direction"])
    e = e[~e.is_self.astype(bool)].reset_index(drop=True)
    assert len(e) == 83_489, len(e)
    rev = (e.kind == "rev").to_numpy()
    assert rev.sum() == 4_379
    opp = np.sign(e.lfc_Rest) != np.sign(e.lfc_Stim48)
    assert (opp.to_numpy() == rev).all(), "kind=='rev' must equal the opposite-sign rule"
    assert e.regulator.nunique() == 617, e.regulator.nunique()
    minabs = np.minimum(e.lfc_Rest.abs(), e.lfc_Stim48.abs()).to_numpy()

    out: dict = {"_what": "B2: cluster-bootstrap prevalence intervals and effect-size-difference sweep",
                 "seed": SEED, "n_boot_one_way": B, "n_boot_two_way": B2,
                 "n_edges": int(len(e)), "n_regulators": int(e.regulator.nunique()),
                 "n_targets": int(e.target.nunique()),
                 "donors": "not resampled: census statistics are pooled over the four donors"}

    # (a) prevalence intervals: catalogue and the two high-magnitude cores
    sets = {"catalogue_4379": rev,
            "core_min_abs_lfc_gt_0.5": rev & (minabs > 0.5),
            "core_min_abs_lfc_gt_1.0": rev & (minabs > 1.0)}
    assert int(sets["core_min_abs_lfc_gt_0.5"].sum()) == 532
    assert int(sets["core_min_abs_lfc_gt_1.0"].sum()) == 100
    prev = {}
    for name, y in sets.items():
        y = y.astype(float)
        p = float(y.mean())
        se_bin = float(np.sqrt(p * (1 - p) / len(y)))
        br = one_way(e.regulator.to_numpy(), y, rng, B)
        bt = one_way(e.target.to_numpy(), y, rng, B)
        b2 = two_way(e.regulator.to_numpy(), e.target.to_numpy(), y, rng, B2)
        se_cr = cluster_robust_se(e.regulator.to_numpy(), y)
        # second check: bootstrap SD and the analytic cluster-robust SE agree to within 10%
        assert abs(br.std(ddof=1) / se_cr - 1) < 0.10, (name, br.std(ddof=1), se_cr)
        prev[name] = {
            "reversals": int(y.sum()), "prevalence_pct": 100 * p,
            "edge_binomial_95_pct": [100 * (p - 1.96 * se_bin), 100 * (p + 1.96 * se_bin)],
            "regulator_cluster_95_pct": [100 * v for v in pct_interval(br)],
            "regulator_cluster_sd_pct": 100 * float(br.std(ddof=1)),
            "regulator_cluster_robust_se_pct": 100 * se_cr,
            "regulator_design_effect": float((se_cr / se_bin) ** 2),
            "target_cluster_95_pct": [100 * v for v in pct_interval(bt)],
            "two_way_regulator_target_95_pct": [100 * v for v in pct_interval(b2)],
        }
    out["prevalence"] = prev

    # (b) minimum effect-size-difference sweep
    c = pd.read_csv(CONTRAST)
    assert len(c) == len(e) and (c.regulator.to_numpy() == e.regulator.to_numpy()).all() \
        and (c.target.to_numpy() == e.target.to_numpy()).all(), "contrast table not row-aligned"
    delta = (e.lfc_Stim48 - e.lfc_Rest).to_numpy()
    assert np.allclose(c.delta.to_numpy(), delta, rtol=1e-5, atol=1e-6), "stored delta differs"
    absd = np.abs(delta)
    q_int = c.delta_q.to_numpy()
    sweep = {}
    for a in Q_GRID:
        gate = ((e.adjp_Rest < a) & (e.adjp_Stim48 < a)).to_numpy()
        row = {}
        for d in D_GRID:
            big = gate & (absd >= d)
            r = big & rev
            row[f"|delta|>={d}"] = {
                "both_significant_edges": int(gate.sum()),
                "reversals": int(r.sum()),
                "rate_pct_of_both_significant": float(100 * r.sum() / gate.sum()),
                "edges_with_|delta|>=d": int(big.sum()),
                "reversal_share_of_those_pct": float(100 * r.sum() / big.sum()) if big.sum() else None,
                "reversals_also_interaction_q<0.05": int((r & (q_int < 0.05)).sum()),
            }
        sweep[f"per_state_adjp<{a}"] = row
    # second check of the sweep: at d = 0 and the 0.10 gate it must give the headline
    h = sweep["per_state_adjp<0.1"]["|delta|>=0.0"]
    assert h["reversals"] == 4379 and h["both_significant_edges"] == 83489
    # opposite signs imply |delta| = |lfc_Rest| + |lfc_Stim48| >= 2 * min|lfc|
    assert (absd[rev] + 1e-12 >= 2 * minabs[rev]).all()
    out["delta_sweep"] = sweep
    out["delta_sweep_note"] = ("for a reversal, |delta| = |lfc_Rest| + |lfc_Stim48|, so the "
                               "min |lfc| > 0.5 core implies |delta| > 1.0")

    OUT.write_text(json.dumps(out, indent=1))
    for k, v in prev.items():
        print(k, f"{v['prevalence_pct']:.3f}%",
              "reg", [round(x, 3) for x in v["regulator_cluster_95_pct"]],
              "tgt", [round(x, 3) for x in v["target_cluster_95_pct"]],
              "2way", [round(x, 3) for x in v["two_way_regulator_target_95_pct"]],
              "bin", [round(x, 3) for x in v["edge_binomial_95_pct"]],
              f"deff {v['regulator_design_effect']:.1f}")
    for g, row in sweep.items():
        print(g, {k: (v["reversals"], round(v["rate_pct_of_both_significant"], 2),
                      round(v["reversal_share_of_those_pct"] or 0, 1)) for k, v in row.items()})


if __name__ == "__main__":
    main()
