#!/usr/bin/env python3
"""R2, Major comment 2 (letter only): what the t3 reference does to effects that are not in question.

The t3 sensitivity analysis of the mixed model (interaction_mixed_model_fit.R; Supplementary Note 5.1) refits nothing:
it refers the same Wald statistic z = beta_S / SE(beta_S) to a t distribution with 3 degrees of freedom and applies
Benjamini-Hochberg (BH) over the 8,707 estimable edges. The model already carries donor-specific random slopes for the
state effect, so the donor variation of the interaction is in SE(beta_S).

This script
  1. reproduces the stored t3 p- and q-values of every estimable edge from z_inter (2 * t3 tail; BH over 8,707 edges)
     and the stored count of edges with t3 interaction support (0 reversals, 0 stable edges);
  2. gives the |z| a single edge needs to pass BH at q < 0.05 over 8,707 tests under each reference, and the largest
     interaction |z| observed;
  3. applies the same two references, with BH over the same 8,707 edges, to the endpoint coefficients of the same fits
     (rest and 48 h knockdown effects) and counts the matched stable edges, whose same-sign effects are not in question,
     with both endpoints significant (q < 0.05) in the census direction.

Inputs  data/revision/interaction_mixed_model_edges.csv.gz, interaction_mixed_model.json
Output  data/revision/r2_t3_reference_endpoints.json
Usage   python3 scripts/revision/r2_t3_reference_endpoints.py
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[2]
REV = ROOT / "data/revision"
EDGES = REV / "interaction_mixed_model_edges.csv.gz"
SUMMARY = REV / "interaction_mixed_model.json"
OUT = REV / "r2_t3_reference_endpoints.json"
DF, Q = 3, 0.05


def bh(p: np.ndarray) -> np.ndarray:
    n = len(p)
    o = np.argsort(p)
    q = np.empty(n)
    q[o] = np.minimum.accumulate((p[o] * n / np.arange(1, n + 1))[::-1])[::-1]
    return np.minimum(q, 1.0)


def two_sided(z: np.ndarray, ref: str) -> np.ndarray:
    return 2 * (stats.t.sf(np.abs(z), DF) if ref == "t3" else stats.norm.sf(np.abs(z)))


def main() -> None:
    d = pd.read_csv(EDGES)
    s = json.loads(SUMMARY.read_text())
    ok = d[d.status == "ok"].copy()
    n = len(ok)
    assert n == s["status_counts"]["ok"] == 8707, n

    # 1. reproduce the stored t3 values
    p3 = two_sided(ok.z_inter.to_numpy(), "t3")
    assert np.allclose(p3, ok.p_inter_t3, rtol=1e-5, atol=1e-12), "t3 p-values not reproduced"
    q3 = bh(p3)
    assert np.allclose(q3, ok.q_inter_t3, rtol=1e-5, atol=1e-12), "t3 q-values not reproduced"
    sup3 = (q3 < Q) & ok.right_sign.to_numpy()
    for kind, key in (("rev", "reversals"), ("stable", "stable_matched")):
        assert int(sup3[ok.kind.to_numpy() == kind].sum()) == s[key]["q05_t3_right_sign"] == 0

    # 2. the bar for one discovery
    bar = {ref: float((stats.t.isf if ref == "t3" else stats.norm.isf)(Q / n / 2, *((DF,) if ref == "t3" else ())))
           for ref in ("normal", "t3")}
    max_abs_z_inter = float(ok.z_inter.abs().max())

    # 3. endpoint effects of the same fits, same references and correction
    ends = {}
    st = ok.kind.to_numpy() == "stable"
    for ref in ("normal", "t3"):
        sig = {}
        for coef, se, census in (("rest", "rest_se", "lfc_Rest"), ("stim", "stim_se", "lfc_Stim48")):
            z = (ok[coef] / ok[se]).to_numpy()
            q = bh(two_sided(z, ref))
            sig[coef] = (q < Q) & (np.sign(ok[coef].to_numpy()) == np.sign(ok[census].to_numpy()))
        ends[ref] = {"stable_rest": int(sig["rest"][st].sum()), "stable_stim48": int(sig["stim"][st].sum()),
                     "stable_both": int((sig["rest"] & sig["stim"])[st].sum())}
    out = {
        "n_estimable_edges": n,
        "n_stable_estimable": int(st.sum()),
        "q_threshold": Q,
        "t3_interaction_support": {"reversals": 0, "stable_matched": 0, "reproduced_from_z": True},
        "abs_z_needed_for_one_bh_discovery": bar,
        "max_abs_z_interaction": max_abs_z_inter,
        "stable_endpoints_significant_census_sign": ends,
        "note": "endpoint coefficients of the same mixed-model fits; BH over the 8,707 estimable edges per endpoint",
    }
    OUT.write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
