#!/usr/bin/env python3
"""Controls for alt_normalisation.py on synthetic shards written in the atlas's own h5ad layout.

The real run reads hours of rows before it reaches its summary, so a bug at the end costs the
whole run. This builds eight small shards that the production atlas_extract.py accepts, with the
traps the real atlas sets switched ON:

  * gene order PERMUTED differently in every shard, so any positional join produces wrong numbers;
  * NTC and single-guide KO cells labelled exactly as the atlas labels them;

and with one effect PLANTED that the three normalisations must treat differently:

  * every CCNC cell carries exactly twice the RNA of a control cell, gene for gene. Its true
    per-gene composition is unchanged, so CP10K and HK must both return ~0 for every CCNC edge,
    while RAW, which has no per-cell denominator, must return ~+1 (log2 of 2). If RAW does not
    move, the raw arm is not raw; if CP10K or HK move, their denominators are wrong.

Uses the real census edges, enrichment table and ENSG map, so the regulator-subset rule runs
on the real inputs. Needs the production atlas_extract.py; pass its directory as argv[1].

Run:  python3 scripts/revision/test_alt_normalisation.py <dir-with-production-atlas_extract.py>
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
N_HK_GENES, N_NTC, N_PER_REG = 260, 400, 4


def s(arr) -> np.ndarray:
    return np.array([str(x).encode() for x in arr], dtype="S")


def write_cat(g: h5py.Group, name: str, values) -> None:
    cats = sorted(set(values))
    code = {c: i for i, c in enumerate(cats)}
    grp = g.create_group(name)
    grp.attrs["encoding-type"] = "categorical"
    grp.create_dataset("categories", data=s(cats))
    grp.create_dataset("codes", data=np.array([code[v] for v in values], dtype=np.int16))


def build(sp: Path) -> None:
    rng = np.random.default_rng(7)
    E = pd.read_csv(ROOT / "data/census/census_master_edges.csv.gz",
                    usecols=["regulator", "regulator_ensg", "target", "target_ensg"])
    tgt = E[["target_ensg", "target"]].drop_duplicates("target_ensg")
    reg = E[["regulator_ensg", "regulator"]].drop_duplicates("regulator_ensg")
    genes = pd.concat([tgt.rename(columns={"target_ensg": "id", "target": "sym"}),
                       reg.rename(columns={"regulator_ensg": "id", "regulator": "sym"})]
                      ).drop_duplicates("id")
    hk = pd.DataFrame({"id": [f"ENSGHK{i:09d}" for i in range(N_HK_GENES)],
                       "sym": [f"HKG{i}" for i in range(N_HK_GENES)]})
    allg = pd.concat([genes, hk], ignore_index=True)
    ids, syms = allg.id.to_numpy(), allg.sym.to_numpy()
    G = len(ids)
    is_hk = np.isin(ids, hk.id)
    other = np.flatnonzero(~is_hk)
    ccnc = reg.loc[reg.regulator == "CCNC", "regulator_ensg"].iloc[0]

    # one fixed per-gene composition shared by every cell; only CCNC's AMOUNT differs
    lam = np.zeros(G)
    lam[is_hk] = 4.0
    lam[other] = rng.gamma(2.0, 0.25, size=other.size)

    for d in ("D1", "D2", "D3", "D4"):
        for st in ("Rest", "Stim48hr"):
            perm = rng.permutation(G)                       # gene order differs by shard
            cells = [("non-targeting", "targeting single sgRNA", f"NTC_{k % 20}", "NTC")
                     for k in range(N_NTC)]
            for _, r in reg.iterrows():
                for k in range(N_PER_REG):
                    cells.append(("targeting", "targeting single sgRNA",
                                  f"{r.regulator}_g{k % 2}", r.regulator_ensg))
            n = len(cells)
            data, indices, indptr, totals = [], [], [0], []
            for gt, gg, gid, pg in cells:
                mult = 2.0 if pg == ccnc else 1.0
                x = rng.poisson(lam * mult)
                x_shard = x[perm]                            # stored in this shard's gene order
                nz = np.flatnonzero(x_shard)
                data.append(x_shard[nz].astype(np.float32)); indices.append(nz.astype(np.int64))
                indptr.append(indptr[-1] + nz.size); totals.append(float(x.sum()))
            with h5py.File(sp / f"{d}_{st}.assigned_guide.h5ad", "w") as f:
                X = f.create_group("X")
                X.attrs["encoding-type"] = "csr_matrix"; X.attrs["encoding-version"] = "0.1.0"
                X.attrs["shape"] = np.array([n, G])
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
                write_cat(var, "feature_types", ["Gene Expression"] * G)
    print(f"built 8 shards: {G} genes ({N_HK_GENES} housekeeping), "
          f"{N_NTC} controls + {len(reg) * N_PER_REG} KO cells each, gene order permuted per shard")


def main() -> None:
    extract_dir = Path(sys.argv[1]).resolve()
    sys.path.insert(0, str(extract_dir))
    import atlas_extract as AX                               # the production module
    AX.MIN_NTC_CELLS, AX.MIN_KO_CELLS = 100, 100             # synthetic shards are small

    spec = importlib.util.spec_from_file_location("altn", HERE / "alt_normalisation.py")
    altn = importlib.util.module_from_spec(spec); spec.loader.exec_module(altn)
    altn.MIN_NTC_CELLS = 100

    with tempfile.TemporaryDirectory() as t:
        sp = Path(t); build(sp)
        out = sp / "alt.json"
        sys.argv = ["alt_normalisation.py", "--data", str(sp), "--extract-dir", str(extract_dir),
                    "--edges", str(ROOT / "data/census/census_master_edges.csv.gz"),
                    "--enrichment", str(ROOT / "data/census/per_regulator_enrichment_all.csv"),
                    "--ensg-map", str(ROOT / "data/revision/regulator_ensg_map.csv"),
                    "--out", str(out)]
        altn.main()
        res = json.loads(out.read_text())
        R = pd.read_csv(sp / "alt_edges.csv.gz")

    assert res["n_regulators"] == 37, res["n_regulators"]
    hk = res["housekeeping"]
    regs = set(pd.read_csv(ROOT / "data/revision/regulator_ensg_map.csv").gene)
    assert not (set(hk["pool_genes"]) & regs), "a knocked-down regulator entered the pool"
    assert hk["per_regulator_min"] >= 200, hk
    used = {r["gene"]: r["hk_genes_used"] for r in res["regulators"]}
    assert used["CCNC"] < hk["pool_size"], "CCNC's own targets were not removed from its set"
    print(f"housekeeping: pool {hk['pool_size']}, per regulator {hk['per_regulator_min']}-"
          f"{hk['per_regulator_max']}, CCNC {used['CCNC']}")
    # The assertions are on PAIRED differences between arms. With four cells per regulator the
    # log of a small-sample mean is biased downward, and that bias is shared by all three arms
    # (a first version of this test asserted absolute levels and failed on it: RAW +0.754, CP10K
    # -0.242, a difference of 0.996). Differencing cancels it and isolates the denominator, which
    # is the only thing the three arms are meant to differ in.
    c = R[R.regulator == "CCNC"]
    o = R[R.regulator != "CCNC"]
    for st in ("Rest", "Stim48hr"):
        d_raw = float(np.nanmedian(c[f"RAW_{st}"] - c[f"CP10K_{st}"]))
        d_hk = float(np.nanmedian(c[f"HK_{st}"] - c[f"CP10K_{st}"]))
        d_raw_other = float(np.nanmedian(o[f"RAW_{st}"] - o[f"CP10K_{st}"]))
        print(f"{st}: CCNC RAW-CP10K {d_raw:+.3f} (planted +1)  HK-CP10K {d_hk:+.3f} (0)  "
              f"other regulators RAW-CP10K {d_raw_other:+.3f} (0)")
        assert abs(d_raw - 1.0) < 0.1, f"RAW must read CCNC's planted 2x RNA as +1, got {d_raw}"
        assert abs(d_hk) < 0.1, f"HK must cancel a uniform 2x, got {d_hk}"
        assert abs(d_raw_other) < 0.1, f"RAW must not move unperturbed regulators, got {d_raw_other}"
    print("controls OK: subset rule, housekeeping exclusion, per-shard gene re-keying, "
          "and the three denominators all behave as designed")


if __name__ == "__main__":
    main()
