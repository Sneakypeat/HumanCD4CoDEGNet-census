#!/usr/bin/env python3
"""Symmetric comparison of donor shift and state shift of regulator maps, from HPC job 614490.

All three correlations compare maps estimated from different cells at the same (donor-pair) depth,
so noise attenuates them alike and they can be compared directly:
  R_donor  same state, different donors        (only the donors change)
  R_same   same donors, different state        (only the state changes)
  R_cross  different donors and different state
Concordance after removing the other factor's noise:
  rho_state = R_cross / sqrt(R_donor(c1) R_donor(c2))   state concordance of the donor-shared map
  rho_donor = R_cross / R_same                          donor concordance of the state-shared map
Both need their denominators >= 0.2. rho_state < rho_donor means the state moves the map more than
donors do. Paired Wilcoxon over regulators where both are defined, repeated on Spearman correlations as a
sensitivity check. Hit-level replication is restated with exact fractions.

Writes data/donor_stability/donor_vs_state_symmetric.json
"""
from __future__ import annotations

import json
from pathlib import Path

import warnings

import numpy as np
import pandas as pd
from scipy.stats import wilcoxon

ROOT = Path(__file__).resolve().parents[2]
D = ROOT / "data/donor_stability/hpc_614490"
OUT = ROOT / "data/donor_stability/donor_vs_state_symmetric.json"
PAIRS = (("Rest", "Stim48hr"), ("Rest", "Stim8hr"), ("Stim8hr", "Stim48hr"))
R_MIN = 0.2

warnings.filterwarnings("ignore", "invalid value encountered in sqrt")  # negative R_donor -> NaN, then excluded
T = pd.read_csv(D / "donor_vs_context_regulators.tsv", sep="\t")
out = {"_what": "donor shift versus state shift, symmetric; from hpc_614490", "R_min": R_MIN}
for c1, c2 in PAIRS:
    rd1, rd2 = T[f"pearson_R_donor_{c1}"], T[f"pearson_R_donor_{c2}"]
    rs, rx = T[f"pearson_R_same_{c1}_{c2}"], T[f"pearson_R_cross_{c1}_{c2}"]
    ok_state = (rd1 >= R_MIN) & (rd2 >= R_MIN)
    ok_donor = rs >= R_MIN
    rho_state = (rx / np.sqrt(rd1 * rd2)).where(ok_state)
    rho_donor = (rx / rs).where(ok_donor)
    both = rho_state.notna() & rho_donor.notna()
    diff = (rho_state - rho_donor)[both]
    raw = T[rd1.notna() & rd2.notna() & rs.notna() & rx.notna()]
    out[f"{c1}_vs_{c2}"] = {
        "raw_medians_all_tested": {"n": int(len(raw)),
                                   "R_donor_mean_of_states": float(((raw[f"pearson_R_donor_{c1}"] + raw[f"pearson_R_donor_{c2}"]) / 2).median()),
                                   "R_same": float(raw[f"pearson_R_same_{c1}_{c2}"].median()),
                                   "R_cross": float(raw[f"pearson_R_cross_{c1}_{c2}"].median())},
        "rho_state": {"n": int(rho_state.notna().sum()), "median": float(rho_state.median())},
        "rho_donor": {"n": int(rho_donor.notna().sum()), "median": float(rho_donor.median())},
        "paired": {"n": int(both.sum()), "median_rho_state": float(rho_state[both].median()),
                   "median_rho_donor": float(rho_donor[both].median()),
                   "median_rho_state_minus_rho_donor": float(diff.median()),
                   "share_state_moves_more": float((diff < 0).mean()),
                   "wilcoxon_p": float(wilcoxon(diff).pvalue) if both.sum() > 10 else None}}
    T[f"rho_donor_{c1}_{c2}"] = rho_donor
    T[f"rho_state_{c1}_{c2}"] = rho_state
# sensitivity: the same paired comparison on Spearman (rank) correlations
out["spearman_sensitivity"] = {}
for c1, c2 in PAIRS:
    rd1, rd2 = T[f"spearman_R_donor_{c1}"], T[f"spearman_R_donor_{c2}"]
    rs, rx = T[f"spearman_R_same_{c1}_{c2}"], T[f"spearman_R_cross_{c1}_{c2}"]
    rho_state = (rx / np.sqrt(rd1 * rd2)).where((rd1 >= R_MIN) & (rd2 >= R_MIN))
    rho_donor = (rx / rs).where(rs >= R_MIN)
    both = rho_state.notna() & rho_donor.notna()
    diff = (rho_state - rho_donor)[both]
    out["spearman_sensitivity"][f"{c1}_vs_{c2}"] = {
        "n": int(both.sum()), "median_rho_state": float(rho_state[both].median()),
        "median_rho_donor": float(rho_donor[both].median()),
        "share_state_moves_more": float((diff < 0).mean()),
        "wilcoxon_p": float(wilcoxon(diff).pvalue) if both.sum() > 10 else None}
H = pd.read_csv(D / "donor_vs_context_hit_replication.tsv", sep="\t")
g = H.groupby(["class", "zbin"])[["n", "replicated", "specificity_replicated"]].sum()
out["hit_replication_all_state_pairs"] = {f"{c}|zbin{b}": {"n": int(r.n), "replicated": float(r.replicated / r.n),
                                                            "specificity_replicated": float(r.specificity_replicated / r.n)}
                                          for (c, b), r in g.iterrows()}
T[["target_contrast", "regulator", "census_regulator", "census_reversals"] +
  [c for c in T.columns if c.startswith(("rho_donor_", "rho_state_"))]].to_csv(
    ROOT / "data/donor_stability/donor_vs_state_symmetric_regulators.tsv", sep="\t", index=False)
OUT.write_text(json.dumps(out, indent=1))
print(json.dumps(out, indent=1))
