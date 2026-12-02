#!/usr/bin/env python3
"""Extract per-guide DE statistics for the census regulators (B4 and R3.2, CSBJ revision).

Source: GWCD4i.DE_stats.by_guide.h5mu, two modalities (guide_1, guide_2). Each row (obs) is one
perturbed gene in one culture condition, fitted on the cells of that guide alone; each column
(var) is a measured gene, keyed by Ensembl ID. Layers: log_fc, lfcSE, p_value, adj_p_value.

For the eligible regulators (eligible_regulators_618.tsv, the census candidate universe) this
writes, per modality, the Rest and Stim48hr rows of the four layers as float32 matrices, plus the
row and column keys and the full obs table of those rows (on-target knockdown, cells per guide,
guide correlation, ...). Nothing is computed here; the analysis runs on this extract so that the
29 GB file is read once.

Usage: python3 guide_level_extract.py --h5mu <by_guide.h5mu> --eligible <tsv> --out <npz>
"""
from __future__ import annotations

import argparse

import h5py
import numpy as np
import pandas as pd

LAYERS = ("log_fc", "lfcSE", "p_value", "adj_p_value")
STATES = ("Rest", "Stim48hr")


def read_col(g: h5py.Group, k: str) -> np.ndarray:
    x = g[k]
    if isinstance(x, h5py.Group):                        # categorical
        cats = np.array([c.decode() if isinstance(c, bytes) else c for c in x["categories"][:]],
                        dtype=object)
        codes = x["codes"][:]
        out = np.where(codes >= 0, cats[np.clip(codes, 0, None)], None)
        return out
    v = x[:]
    if v.dtype.kind in "SO":
        v = np.array([s.decode() if isinstance(s, bytes) else s for s in v], dtype=object)
    return v


def obs_frame(g: h5py.Group) -> pd.DataFrame:
    cols = [k for k in g.keys() if not k.startswith("__")]
    return pd.DataFrame({k: read_col(g, k) for k in cols})


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--h5mu", required=True)
    ap.add_argument("--eligible", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    elig = pd.read_csv(a.eligible, sep="\t")
    assert len(elig) == 618 and elig.regulator_id.is_unique, len(elig)
    regs = set(elig.regulator_id)
    save: dict = {}
    with h5py.File(a.h5mu, "r") as f:
        var_sets = []
        for m in ("guide_1", "guide_2"):
            g = f["mod"][m]
            obs = obs_frame(g["obs"])
            var = read_col(g["var"], "gene_ids")
            var_sets.append(tuple(var))
            obs["row"] = np.arange(len(obs))
            sel = obs[obs.target_contrast.isin(regs) & obs.culture_condition.isin(STATES)]
            rows = np.sort(sel.row.to_numpy())
            sel = sel.set_index("row").loc[rows].reset_index()
            print(f"{m}: {len(obs)} rows, {len(var)} genes; kept {len(rows)} rows for "
                  f"{sel.target_contrast.nunique()} regulators", flush=True)
            for L in LAYERS:
                save[f"{m}__{L}"] = g["layers"][L][rows, :].astype(np.float32)
            save[f"{m}__var"] = np.array(var, dtype="U20")
            save[f"{m}__obs_json"] = np.array(sel.to_json(orient="records"))
    assert var_sets[0] == var_sets[1], "guide modalities differ in gene order; join by ID"
    np.savez_compressed(a.out, **save)
    print("wrote", a.out, flush=True)


if __name__ == "__main__":
    main()
