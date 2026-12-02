#!/usr/bin/env python3
"""Controls for atlas_cellcycle_viability.py on synthetic shards in the atlas's own h5ad layout.

Traps switched ON: gene order permuted differently in every shard; NTC and single-guide KO cells
labelled as the atlas labels them. Effects PLANTED:
  * CCNC cells carry four times the expression of every G2M signature gene (a composition change),
    so CCNC must score higher on G2M and be called G2M more often than controls;
  * per-gene control-cell detection must equal 1 - exp(-lambda * depth factor) and the per-gene
    means must agree across shards whatever the shard's gene order;
  * cell counts per perturbation and per guide must equal the design.

Run:  python3 scripts/revision/test_atlas_cellcycle_viability.py <dir-with-production-atlas_extract.py>
"""
from __future__ import annotations

import importlib.util
import json
import sys
import tempfile
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
N_NTC, N_PER_REG, N_FILL = 300, 6, 400


def s(arr) -> np.ndarray:
    return np.array([str(x).encode() for x in arr], dtype="S")


def write_cat(g: h5py.Group, name: str, values) -> None:
    cats = sorted(set(values))
    code = {c: i for i, c in enumerate(cats)}
    grp = g.create_group(name)
    grp.attrs["encoding-type"] = "categorical"
    grp.create_dataset("categories", data=s(cats))
    grp.create_dataset("codes", data=np.array([code[v] for v in values], dtype=np.int16))


def build(sp: Path, mod) -> dict:
    rng = np.random.default_rng(11)
    reg = pd.read_csv(ROOT / "data/revision/regulator_ensg_map.csv")
    sig = sorted(set(mod.S_GENES) | set(mod.G2M_GENES))
    genes = pd.concat([
        reg.rename(columns={"gene": "sym", "regulator_ensg": "id"}),
        pd.DataFrame({"sym": sig, "id": [f"ENSGSIG{i:08d}" for i in range(len(sig))]}),
        pd.DataFrame({"sym": [f"FILL{i}" for i in range(N_FILL)],
                      "id": [f"ENSGFIL{i:08d}" for i in range(N_FILL)]})], ignore_index=True)
    genes = genes.drop_duplicates("sym").drop_duplicates("id").reset_index(drop=True)
    ids, syms = genes.id.to_numpy(), genes.sym.to_numpy()
    G = len(ids)
    lam = rng.gamma(2.0, 0.6, size=G)
    g2m_mask = np.isin(syms, mod.G2M_GENES)
    ccnc = reg.loc[reg.gene == "CCNC", "regulator_ensg"].iloc[0]
    design = {"lam": lam, "ids": ids, "ccnc": ccnc, "regs": reg.regulator_ensg.tolist()}
    for d in ("D1", "D2", "D3", "D4"):
        for st in ("Rest", "Stim48hr"):
            perm = rng.permutation(G)
            cells = [("non-targeting", "targeting single sgRNA", f"NTC-{k % 15}", "") for k in range(N_NTC)]
            for _, r in reg.iterrows():
                for k in range(N_PER_REG):
                    cells.append(("targeting", "targeting single sgRNA", f"{r.gene}-{k % 2 + 1}",
                                  r.regulator_ensg))
            data, indices, indptr, totals = [], [], [0], []
            for gt, gg, gid, pg in cells:
                mu = lam.copy()
                if pg == ccnc:
                    mu[g2m_mask] *= 4.0
                x = rng.poisson(mu)[perm]
                nz = np.flatnonzero(x)
                data.append(x[nz].astype(np.float32)); indices.append(nz.astype(np.int64))
                indptr.append(indptr[-1] + nz.size); totals.append(float(x.sum()))
            n = len(cells)
            with h5py.File(sp / f"{d}_{st}.assigned_guide.h5ad", "w") as f:
                X = f.create_group("X")
                X.attrs["encoding-type"] = "csr_matrix"; X.attrs["shape"] = np.array([n, G])
                X.create_dataset("data", data=np.concatenate(data))
                X.create_dataset("indices", data=np.concatenate(indices))
                X.create_dataset("indptr", data=np.array(indptr, dtype=np.int64))
                obs = f.create_group("obs"); obs.attrs["_index"] = "_index"
                obs.create_dataset("_index", data=s([f"c{i}_{d}_{st}_x" for i in range(n)]))
                write_cat(obs, "guide_type", [c[0] for c in cells])
                write_cat(obs, "guide_group", [c[1] for c in cells])
                write_cat(obs, "guide_id", [c[2] for c in cells])
                write_cat(obs, "perturbed_gene_id", [c[3] for c in cells])
                obs.create_dataset("low_quality", data=np.zeros(n, bool))
                obs.create_dataset("total_counts", data=np.array(totals, np.float32))
                var = f.create_group("var"); var.attrs["_index"] = "_index"
                var.create_dataset("_index", data=s(ids[perm]))
                var.create_dataset("gene_name", data=s(syms[perm]))
                var.create_dataset("mt", data=np.zeros(G, bool))
    return design


def main() -> None:
    extract_dir = Path(sys.argv[1]).resolve()
    sys.path.insert(0, str(extract_dir))
    import atlas_extract as AX
    AX.MIN_NTC_CELLS, AX.MIN_KO_CELLS = 100, 100
    spec = importlib.util.spec_from_file_location("ccv", HERE / "atlas_cellcycle_viability.py")
    mod = importlib.util.module_from_spec(spec); spec.loader.exec_module(mod)
    mod.MIN_NTC_CELLS = 100
    with tempfile.TemporaryDirectory() as tmp:
        sp, out = Path(tmp) / "data", Path(tmp) / "out"
        sp.mkdir()
        dz = build(sp, mod)
        sys.argv = ["x", "--data", str(sp), "--extract-dir", str(extract_dir),
                    "--ensg-map", str(ROOT / "data/revision/regulator_ensg_map.csv"),
                    "--out-dir", str(out)]
        mod.main()
        C = pd.read_csv(out / "cellcycle_percell.csv.gz")
        N = pd.read_csv(out / "ntc_gene_stats.csv.gz")
        P = pd.read_csv(out / "perturbation_counts.csv.gz")
        Gc = pd.read_csv(out / "guide_counts.csv.gz")
        meta = json.loads((out / "atlas_cellcycle_viability.json").read_text())

    # 1. detection and means agree across shards whatever the gene order, and with the design
    lam = pd.Series(dz["lam"], index=dz["ids"])
    w = N.pivot_table(index="gene_ensg", columns=["donor", "state"], values="mean_cp10k")
    # a positional join would give near-zero agreement between differently ordered shards
    r_min = float(w.corr().min().min())
    assert r_min > 0.9, f"per-gene means disagree across shards: min r {r_min:.3f}"
    det = N.groupby("gene_ensg").det_frac.mean()
    expect = 1 - np.exp(-lam.loc[det.index])
    err = float(np.abs(det - expect).max())
    assert err < 0.08, f"detection differs from 1-exp(-lambda) by {err:.3f}"
    # 2. planted G2M shift in CCNC, none in the other regulators
    ko = C[~C.is_ntc]
    ccnc = ko[ko.perturbed_gene == dz["ccnc"]]
    other = ko[ko.perturbed_gene != dz["ccnc"]]
    ntc = C[C.is_ntc]
    d_ccnc = ccnc.G2M_score.mean() - ntc.G2M_score.mean()
    d_other = other.G2M_score.mean() - ntc.G2M_score.mean()
    assert d_ccnc > 0.5 and abs(d_other) < 0.05, (d_ccnc, d_other)
    assert (ccnc.phase == "G2M").mean() > (ntc.phase == "G2M").mean() + 0.3
    # 3. counts equal the design
    pk = P[P.perturbed_gene != "NTC"]
    assert (pk.n_cells == N_PER_REG).all() and len(pk) == 8 * len(dz["regs"])
    assert (P[P.perturbed_gene == "NTC"].n_cells == N_NTC).all()
    assert (Gc[Gc.perturbed_gene != "NTC"].n_cells == N_PER_REG // 2).all()
    assert len(C) == 8 * (N_NTC + N_PER_REG * len(dz["regs"]))
    assert not meta["regulators_without_cells"]
    print(f"PASS: detection max err {err:.3f}; CCNC G2M shift {d_ccnc:+.2f} vs others "
          f"{d_other:+.3f}; CCNC G2M-phase {(ccnc.phase == 'G2M').mean():.2f} vs NTC "
          f"{(ntc.phase == 'G2M').mean():.2f}; counts exact")


if __name__ == "__main__":
    main()
