#!/usr/bin/env python3
"""Interaction-level test for every census edge, for the CSBJ revision.

Reviewers 2 and 3 both ask the same question: an opposite-sign pair of separately significant
coefficients is not a test that the two coefficients differ. The Methods describe the contrast but
no result is reported. This script computes it for all 83,489 trans edges and reports how many of
the 4,379 reversals survive.

Contrast, per edge:
    delta  = lfc_Stim48 - lfc_Rest
    se     = sqrt(se_Rest^2 + se_Stim48^2)
    z      = delta / se,  two-sided p, Benjamini-Hochberg over all tested trans edges.

Independence: the Rest and Stim48hr coefficients are estimated from disjoint sets of cells (separate
culture conditions in the atlas), so the two estimates carry no shared observations and the variance
of the difference is the sum of the variances. This is stated because reviewer 3 asks for it. The
remaining shared quantity is the non-targeting reference within each state, which is also
state-specific, so it does not induce a cross-state covariance either. Any residual positive
covariance would make this test conservative, since it would shrink the true variance of the
difference; a negative covariance would make it anti-conservative, and we have no mechanism for one.

Reported alongside: a threshold sweep over the per-state adjusted-p gate (0.10, 0.05, 0.01) and over
a minimum |lfc| at both endpoints, since both reviewers ask for the headline rate as a function of
those choices.

Writes data/revision/interaction_contrast_census.json
       data/revision/interaction_contrast_edges.csv.gz  (per-edge delta, se, z, p, q)
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm

ROOT = Path(__file__).resolve().parents[2]
CENSUS = ROOT / "data/census/census_master_edges.csv.gz"
OUT = ROOT / "data/revision"
Q_GRID = (0.01, 0.05, 0.10)
LFC_GRID = (0.0, 0.25, 0.5, 1.0)


def bh(p: np.ndarray) -> np.ndarray:
    """Benjamini-Hochberg adjusted p-values."""
    n = len(p)
    order = np.argsort(p)
    ranked = p[order] * n / np.arange(1, n + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    q = np.empty(n)
    q[order] = np.minimum(ranked, 1.0)
    return q


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    df = pd.read_csv(CENSUS)
    df = df[~df["is_self"].astype(bool)].copy()
    assert len(df) == 83489, len(df)
    assert (df["kind"] == "rev").sum() == 4379, (df["kind"] == "rev").sum()
    assert np.isfinite(df[["lfc_Rest", "se_Rest", "lfc_Stim48", "se_Stim48"]].to_numpy()).all()
    assert (df[["se_Rest", "se_Stim48"]].to_numpy() > 0).all()

    df["delta"] = df["lfc_Stim48"] - df["lfc_Rest"]
    df["delta_se"] = np.hypot(df["se_Rest"], df["se_Stim48"])
    df["delta_z"] = df["delta"] / df["delta_se"]
    df["delta_p"] = 2 * norm.sf(np.abs(df["delta_z"]))
    df["delta_q"] = bh(df["delta_p"].to_numpy())
    rev = df["kind"] == "rev"

    out = {
        "_what": "interaction-level contrast (Stim48 minus Rest) for every census trans edge",
        "_independence": "Rest and Stim48hr coefficients come from disjoint cells; Var(delta) = se_Rest^2 + se_Stim48^2",
        "n_trans_edges": int(len(df)),
        "n_reversals": int(rev.sum()),
        "bh_over": "all 83,489 trans edges",
        "interaction_significant": {
            f"q<{q}": {
                "all_edges": int((df["delta_q"] < q).sum()),
                "reversals": int((df.loc[rev, "delta_q"] < q).sum()),
                "reversals_pct": float(100 * (df.loc[rev, "delta_q"] < q).mean()),
                "stable": int((df.loc[~rev, "delta_q"] < q).sum()),
                "stable_pct": float(100 * (df.loc[~rev, "delta_q"] < q).mean()),
            } for q in Q_GRID},
    }

    # a reversal that also passes the interaction test, by minimum |lfc| at both endpoints
    both = np.minimum(df["lfc_Rest"].abs(), df["lfc_Stim48"].abs())
    out["reversals_by_min_abs_lfc"] = {
        f"min|lfc|>={m}": {
            "reversals": int((rev & (both >= m)).sum()),
            "also_interaction_q<0.05": int((rev & (both >= m) & (df["delta_q"] < 0.05)).sum()),
        } for m in LFC_GRID}

    # headline rate as a function of the per-state adjusted-p gate, recomputed from scratch
    sweep = {}
    for a in Q_GRID:
        keep = (df["adjp_Rest"] < a) & (df["adjp_Stim48"] < a)
        opp = keep & (np.sign(df["lfc_Rest"]) != np.sign(df["lfc_Stim48"]))
        sweep[f"per_state_adjp<{a}"] = {
            "both_significant": int(keep.sum()),
            "opposite_sign": int(opp.sum()),
            "rate_pct": float(100 * opp.sum() / keep.sum()),
            "opposite_sign_and_interaction_q<0.05": int((opp & (df["delta_q"] < 0.05)).sum()),
        }
    out["per_state_threshold_sweep"] = sweep

    # direction balance among the interaction-supported reversals
    sup = rev & (df["delta_q"] < 0.05)
    out["direction_balance"] = {
        "all_reversals": df.loc[rev, "direction"].value_counts().to_dict(),
        "interaction_supported": df.loc[sup, "direction"].value_counts().to_dict(),
    }

    cols = ["regulator", "target", "lfc_Rest", "se_Rest", "lfc_Stim48", "se_Stim48",
            "kind", "direction", "delta", "delta_se", "delta_z", "delta_p", "delta_q"]
    df[cols].to_csv(OUT / "interaction_contrast_edges.csv.gz", index=False, float_format="%.6g")
    (OUT / "interaction_contrast_census.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
