#!/usr/bin/env python3
"""Small local inputs for the HPC donor-versus-context job: pooled DE-gene counts per
perturbation and condition (GWCD4i.DE_stats.h5ad obs) and the census regulators with their
reversal counts. Writes data/donor_stability/{pooled_de_counts,census_regulators}.tsv
"""
from __future__ import annotations

import sys
from pathlib import Path

import h5py
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT / "scripts"), str(ROOT / "scripts/analysis")]
from arce_protein_rna_concordance import ZHU, categorical  # noqa: E402

OUT = ROOT / "data/donor_stability"
with h5py.File(ZHU, "r") as f:
    o = pd.DataFrame({k: categorical(f["obs"], k) if isinstance(f["obs"][k], h5py.Group) else f["obs"][k][:]
                      for k in ("target_contrast", "target_contrast_gene_name", "culture_condition", "n_total_de_genes")})
for k in ("target_contrast", "target_contrast_gene_name", "culture_condition"):
    o[k] = o[k].astype(str)
o.to_csv(OUT / "pooled_de_counts.tsv", sep="\t", index=False)
e = pd.read_csv(ROOT / "data/census/census_master_edges.csv.gz", usecols=["regulator", "regulator_ensg", "is_self", "kind"])
e = e[~e["is_self"]]
r = e.groupby(["regulator", "regulator_ensg"])["kind"].agg(census_edges="size", reversals=lambda k: int((k == "rev").sum())).reset_index()
r.to_csv(OUT / "census_regulators.tsv", sep="\t", index=False)
print(len(o), "pooled rows;", len(r), "census regulators")
