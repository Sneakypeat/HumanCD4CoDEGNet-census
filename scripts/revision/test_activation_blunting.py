#!/usr/bin/env python3
"""Negative and positive controls for activation_blunting.py, on synthetic shards.

Three bugs in the first versions of that script were caught on the cluster, one round trip each:
the activated sub-state inferred from a control rise that cannot exist by construction; regulators
matched by symbol where the sufficient statistics key by ENSG; and np.vstack averaging every
regulator together. This test runs the whole script locally in seconds so the next bug is caught
here instead.

  negative control  pure noise: no association may be flagged as supporting blunting
  positive control  regulator i pushes 4*i cells from the most to the least activated tertile at
                    48 h and carries burden i: the script must return rho = -1 and flag it

Run:  python3 scripts/revision/test_activation_blunting.py
"""
from __future__ import annotations

import json
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
SCRIPT = HERE / "activation_blunting.py"
N_REG, N_GENE = 12, 40


def build(sp: Path, plant: bool) -> None:
    rng = np.random.default_rng(1)
    (sp / "work").mkdir(parents=True, exist_ok=True)
    genes = np.array([f"ENSG{i:011d}" for i in range(N_GENE)], dtype=object)
    regs = [f"REG{i}" for i in range(N_REG)]
    ensg = {r: f"ENSGR{i:010d}" for i, r in enumerate(regs)}
    for d in ("D1", "D2", "D3", "D4"):
        for s in ("Rest", "Stim48hr"):
            guides, gg, ntc = [], [], []
            for r in regs:
                for k in range(2):
                    guides.append(f"{r}_g{k}"); gg.append(ensg[r]); ntc.append(False)
            for k in range(30):
                guides.append(f"NTC::n{k}"); gg.append("NTC"); ntc.append(True)
            nt = np.array(ntc)
            counts = rng.integers(20, 60, size=(len(guides), 3))
            counts[nt] = 40                                   # controls tertile by construction
            if plant and s == "Stim48hr":
                for i, r in enumerate(regs):
                    counts[np.array(gg) == ensg[r]] = [40 + 4 * i, 40, max(40 - 4 * i, 1)]
            base = rng.gamma(2, 1, size=N_GENE)
            scaled = base[None, None, :] * counts[:, :, None] * rng.lognormal(0, 0.1, (len(guides), 3, N_GENE))
            np.savez(sp / "work" / f"{d}_{s}.sufstat.npz", scaled_sum=scaled, counts_by_state=counts,
                     guides=np.array(guides, dtype=object), guide_gene=np.array(gg, dtype=object),
                     is_ntc_guide=nt, target_genes=genes,
                     donor=np.array([d], dtype=object), condition=np.array([s], dtype=object))
    E = pd.DataFrame([{"regulator": r, "target_ensg": g, "is_self": False,
                       "kind": "rev" if rng.random() < 0.2 else "stable"}
                      for r in regs for g in genes[:15]])
    E.to_csv(sp / "edges.csv.gz", index=False)
    enr = pd.DataFrame({"gene": regs, "n_both": 15})
    # burden keyed by NAME; assigning by row order would follow alphabetical REG0, REG1, REG10 ...
    enr["n_inv"] = enr.gene.str.replace("REG", "").astype(int) if plant else rng.integers(0, 8, N_REG)
    enr["rate"] = enr.n_inv / enr.n_both
    enr.to_csv(sp / "enr.csv", index=False)
    o = enr[["gene"]].copy()
    o["n_lost"] = rng.integers(0, 5, N_REG); o["n_gained"] = rng.integers(0, 5, N_REG)
    o["n_rev"] = o.n_lost + o.n_gained; o["frac_lost"] = o.n_lost / o.n_rev.clip(lower=1)
    o.to_csv(sp / "orient.csv", index=False)
    pd.DataFrame({"gene": regs, "regulator_ensg": [ensg[r] for r in regs]}).to_csv(sp / "map.csv", index=False)


def run(sp: Path) -> dict:
    subprocess.run([sys.executable, str(SCRIPT), "--work", str(sp / "work"), "--census", str(sp / "enr.csv"),
                    "--orientation", str(sp / "orient.csv"), "--ensg-map", str(sp / "map.csv"),
                    "--edges", str(sp / "edges.csv.gz"), "--out", str(sp / "out.json")],
                   check=True, capture_output=True, text=True)
    return json.loads((sp / "out.json").read_text())


def main() -> None:
    with tempfile.TemporaryDirectory() as t:
        sp = Path(t) / "neg"; build(sp, plant=False); out = run(sp)
        flagged = [k for k, v in out["association"].items() if v["supports_blunting"]]
        assert not flagged, f"noise flagged as blunting: {flagged}"
        print("negative control OK: noise supports nothing")

        sp = Path(t) / "pos"; build(sp, plant=True); out = run(sp)
        a = out["association"]["act_score_Stim48hr__burden"]
        assert a["spearman_rho"] < -0.95 and a["supports_blunting"], a
        print(f"positive control OK: planted blunting rho={a['spearman_rho']:.3f}, flagged")


if __name__ == "__main__":
    main()
