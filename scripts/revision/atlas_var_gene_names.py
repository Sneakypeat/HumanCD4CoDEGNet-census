#!/usr/bin/env python3
"""Write the raw atlas gene table (Ensembl ID -> gene name) from one shard's var.

The released DE-statistics file carries symbols only for the ~10k DE-tested genes, so genes
outside the census (for example the activation-score markers) need the raw atlas var.
Run on the cluster: python3 atlas_var_gene_names.py data/D1_Rest.assigned_guide.h5ad out.tsv
"""
from __future__ import annotations

import sys

import h5py


def decode(values) -> list[str]:
    return [v.decode() if isinstance(v, bytes) else str(v) for v in values]


def main(shard: str, dst: str) -> None:
    with h5py.File(shard, "r") as f:
        var = f["var"]
        ids = decode(var["gene_ids"][:])
        node = var["gene_name"]
        if isinstance(node, h5py.Group):
            cats = decode(node["categories"][:])
            names = [cats[c] if c >= 0 else "" for c in node["codes"][:]]
        else:
            names = decode(node[:])
    assert len(ids) == len(names) == 18_130 and len(set(ids)) == 18_130
    assert all(g.startswith("ENSG") or g.startswith("CUSTOM") for g in ids)
    with open(dst, "w") as out:
        out.write("gene_id\tgene_name\n")
        for g, n in sorted(zip(ids, names)):
            out.write(f"{g}\t{n}\n")
    print(f"{dst}: {len(ids)} genes")


if __name__ == "__main__":
    main(*sys.argv[1:3])
