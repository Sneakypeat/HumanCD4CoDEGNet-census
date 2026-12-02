#!/usr/bin/env python3
"""Gene-level knockdown maps of the panel-c regulators in every donor-pair modality and state.

Feeds panel b of Supplementary Figure S7 (state rewiring gap), which plots the individual donor-pair
correlations behind each regulator's means. Uses the constants and helpers of scripts/hpc/donor_vs_context_shift.py, so a map
here is the same object as in HPC job 614490: knockdown z-scores over measured genes, the
regulator's own gene removed, z clipped at +/-ZCLIP. Every correlation is recomputed per split and
the split averages must equal the job's per-regulator table.

Writes data/donor_stability/example_maps.tsv.gz      (genes x regulator|modality|state)
       data/donor_stability/example_maps_check.json  (per-split r and the HPC comparison)
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts/hpc"))
from donor_vs_context_shift import PAIRS, SPLITS, STATES, ZCLIP, cat, rowcorr  # noqa: E402

H5MU = ROOT.parent / "data/GWCD4i.DE_stats.by_donors.h5mu"
HPC = ROOT / "data/donor_stability/hpc_614490/donor_vs_context_regulators.tsv"
OUT = ROOT / "data/donor_stability"
EXAMPLES = ("CCNC", "TADA2B", "ARNT", "AHR", "MED12")


def main() -> None:
    T = pd.read_csv(HPC, sep="\t").set_index("regulator")
    cols, genes = {}, None
    with h5py.File(H5MU, "r") as f:
        for mod in sorted({m for s in SPLITS for m in s}):
            g = f["mod"][mod]
            gid = cat(g["var"], "gene_ids")
            if genes is None:
                genes, gname = gid, cat(g["var"], "gene_name")
            assert (gid == genes).all(), f"gene order differs in {mod}"
            name = cat(g["obs"], "target_contrast_gene_name")
            cond = cat(g["obs"], "culture_condition")
            contrast = cat(g["obs"], "target_contrast")
            for reg in EXAMPLES:
                own = T.loc[reg, "target_contrast"]
                for st in STATES:
                    rows = np.flatnonzero((name == reg) & (cond == st) & (contrast == own))
                    assert len(rows) == 1, (mod, reg, st, len(rows))
                    z = g["layers"]["zscore"][int(rows[0]), :].astype(np.float32)
                    z[genes == own] = np.nan                       # the regulator's own gene
                    cols[f"{reg}|{mod}|{st}"] = np.clip(z, -ZCLIP, ZCLIP)
    M = pd.DataFrame(cols); M.insert(0, "gene_name", gname); M.insert(0, "gene_id", genes)

    def r(a: str, b: str) -> float:
        return float(rowcorr(M[[a]].to_numpy().T, M[[b]].to_numpy().T)[0])

    check = {}
    for reg in EXAMPLES:
        per = {"donor": {st: [r(f"{reg}|{A}|{st}", f"{reg}|{B}|{st}") for A, B in SPLITS] for st in STATES},
               "same": {}, "cross": {}, "same_members": {}}
        for c1, c2 in PAIRS:
            # individual same-donor correlations, pair A and pair B of each split
            per["same_members"][f"{c1}_{c2}"] = [[r(f"{reg}|{A}|{c1}", f"{reg}|{A}|{c2}"), r(f"{reg}|{B}|{c1}", f"{reg}|{B}|{c2}")]
                                                 for A, B in SPLITS]
            per["same"][f"{c1}_{c2}"] = [(r(f"{reg}|{A}|{c1}", f"{reg}|{A}|{c2}") + r(f"{reg}|{B}|{c1}", f"{reg}|{B}|{c2}")) / 2
                                         for A, B in SPLITS]
            per["cross"][f"{c1}_{c2}"] = [(r(f"{reg}|{A}|{c1}", f"{reg}|{B}|{c2}") + r(f"{reg}|{B}|{c1}", f"{reg}|{A}|{c2}")) / 2
                                          for A, B in SPLITS]
        # the split averages must reproduce the HPC table exactly
        for st, v in per["donor"].items():
            assert abs(np.mean(v) - T.loc[reg, f"pearson_R_donor_{st}"]) < 1e-5, (reg, st)
        for kind in ("same", "cross"):
            for k, v in per[kind].items():
                assert abs(np.mean(v) - T.loc[reg, f"pearson_R_{kind}_{k}"]) < 1e-5, (reg, kind, k)
        check[reg] = per
    M.to_csv(OUT / "example_maps.tsv.gz", sep="\t", index=False, float_format="%.5g")
    (OUT / "example_maps_check.json").write_text(json.dumps(
        {"_what": "per-split map correlations of example regulators; split means equal hpc_614490",
         "splits": [list(s) for s in SPLITS], "regulators": check}, indent=1))
    print(f"[maps] {len(EXAMPLES)} regulators x {len(SPLITS) * 2} modalities x {len(STATES)} states; "
          f"{len(M)} genes; split means match HPC job 614490")


if __name__ == "__main__":
    main()
