#!/usr/bin/env python3
"""How far does the atlas regulator map move between donors? Summary of the atlas's own
cross-donor reproducibility fields, by condition, for perturbations with >= 50 DE genes, plus the
paper's edge-level reversal holdout (Figure 1g) for comparison.

donor_correlation_hits_* = Pearson correlation of per-gene log2FC between disjoint donor pairs,
restricted to the perturbation's hit genes (mean or minimum over the disjoint comparisons; release
readme). Writes data/donor_stability/atlas_donor_reproducibility_summary.json
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT / "scripts"), str(ROOT / "scripts/analysis")]
from arce_protein_rna_concordance import ZHU, categorical  # noqa: E402

OUT = ROOT / "data/donor_stability/atlas_donor_reproducibility_summary.json"
COLS = ["culture_condition", "n_total_de_genes", "donor_correlation_all_mean", "donor_correlation_all_min",
        "donor_correlation_hits_mean", "donor_correlation_hits_min"]

with h5py.File(ZHU, "r") as f:
    o = pd.DataFrame({c: (categorical(f["obs"], c) if isinstance(f["obs"][c], h5py.Group) else f["obs"][c][:])
                      for c in COLS})
o["culture_condition"] = o["culture_condition"].astype(str)
strong = o[(o["n_total_de_genes"] >= 50) & o["donor_correlation_hits_min"].notna()]
out = {"_what": "atlas cross-donor reproducibility of regulator maps (strong perturbations, >= 50 DE genes)"}
for c, d in strong.groupby("culture_condition"):
    out[c] = {"n_perturbations": int(len(d))}
    for k in COLS[2:]:
        q = d[k].quantile([0.25, 0.5, 0.75]).round(3).tolist()
        out[c][k] = {"q25": q[0], "median": q[1], "q75": q[2]}
h = json.loads((ROOT / "data/holdout/holdout_donors_results.json").read_text())["by_threshold"][">0"]
out["paper_reversal_holdout_fig1g"] = {"unique_edges": h["n_unique_edges"], "regulators": h["n_regulators"],
                                       "reproduced_both_signs": h["unique_repro"], "null_mean": h["perm_null_mean"]}
OUT.write_text(json.dumps(out, indent=1))
print(json.dumps(out, indent=1))
