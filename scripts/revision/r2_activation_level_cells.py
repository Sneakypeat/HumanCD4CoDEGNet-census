#!/usr/bin/env python3
"""R2 Major 5: perturbed and control cells in each activation level.

Input: the cluster table of donor x condition x guide units of the state decomposition
(data/revision/cluster/atlas_decomposition_units.csv.gz, copied from
$HOME/projects/codeg_atlas/work/ on 9 Dec 2026; sha256 pinned below, the same pin as composition_both_endpoints.py).
Per unit: n_ko_cells and the fractions of knockdown (f_ko_k) and control (f_ctrl_k) cells in levels k = 0, 1, 2
(least to most activated; tertiles of each donor's own control cells in each condition).
Control totals per donor and condition: data/revision/cellcycle_viability/perturbation_counts.csv.gz.

Reported, for the 617 census regulators: knockdown cells per level and condition (total, per-regulator median and
range over donors and guides pooled), regulators with at least 10 knockdown cells in every level in all four donors,
and control cells per level.

Writes data/revision/r2_activation_level_cells.json
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
REV = ROOT / "data/revision"
UNITS = REV / "cluster/atlas_decomposition_units.csv.gz"
UNITS_SHA = "b5150a297222c135069b9c85b153b0343381dfafe376c68e9e7772d9c6223cdc"
LEVELS = ("least activated", "middle", "most activated")


def main() -> None:
    assert hashlib.sha256(UNITS.read_bytes()).hexdigest() == UNITS_SHA, "units table differs from the pinned copy"
    u = pd.read_csv(UNITS)
    c = pd.read_csv(ROOT / "data/census/census_master_edges.csv.gz", usecols=["regulator", "regulator_ensg", "is_self"])
    regs = set(c[~c.is_self.astype(bool)].regulator_ensg)
    assert len(regs) == 617
    u = u[u.perturbed_gene.isin(regs)].copy()
    assert u.perturbed_gene.nunique() >= 600, u.perturbed_gene.nunique()
    for k in range(3):
        u[f"ko_{k}"] = u.n_ko_cells * u[f"f_ko_{k}"]
    out = {"_what": "knockdown and control cells per activation level, census regulators",
           "units_sha256": UNITS_SHA, "n_units": int(len(u)), "regulators": int(u.perturbed_gene.nunique()),
           "by_condition": {}}
    pc = pd.read_csv(REV / "cellcycle_viability/perturbation_counts.csv.gz")
    ntc = pc[pc.perturbed_gene.str.contains("NTC", case=False)]
    for cond, d in u.groupby("condition"):
        per_reg = d.groupby("perturbed_gene")[["ko_0", "ko_1", "ko_2"]].sum()
        per_reg_donor = d.groupby(["perturbed_gene", "donor"])[["ko_0", "ko_1", "ko_2"]].sum()
        ok = (per_reg_donor.min(axis=1) >= 10).groupby("perturbed_gene").agg(lambda s: bool(s.all()) and len(s) == 4)
        nt = ntc[ntc.state == cond].n_cells.sum()
        fc = [float(np.average(d[f"f_ctrl_{k}"], weights=d.n_ko_cells)) for k in range(3)]
        out["by_condition"][cond] = {
            "knockdown_cells_total": {LEVELS[k]: int(round(d[f"ko_{k}"].sum())) for k in range(3)},
            "knockdown_cells_per_regulator_median": {LEVELS[k]: float(per_reg[f"ko_{k}"].median()) for k in range(3)},
            "knockdown_cells_per_regulator_min": {LEVELS[k]: float(per_reg[f"ko_{k}"].min()) for k in range(3)},
            "regulators_ge10_cells_every_level_all_donors": int(ok.sum()),
            "regulators": int(len(per_reg)),
            "control_cells_total": int(nt),
            "control_fraction_per_level": {LEVELS[k]: fc[k] for k in range(3)},
            "control_cells_per_level_approx": {LEVELS[k]: int(round(nt * fc[k])) for k in range(3)}}
    (REV / "r2_activation_level_cells.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
