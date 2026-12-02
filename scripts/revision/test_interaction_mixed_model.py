#!/usr/bin/env python3
"""Controls for the B9 interaction model, on synthetic shards in the atlas's own h5ad layout.

Builds eight small shards that the production atlas_extract.py accepts, with the atlas's lane
structure copied exactly: every lane holds ONE activation state, resting lanes are shared by
D1+D2 or by D3+D4, 48 h lanes by all four donors. Gene order is permuted per shard. Cells are
negative-binomial (gamma-Poisson), library sizes vary, guides differ in efficiency, and the
perturbation effect varies by donor. Then stage 1 (extract) and stage 2 (fit) run unchanged.

Planted, 15 targets each:
  FLIP   effect +0.8 log2 at rest, -0.8 at 48 h          interaction -1.6 x guide efficiency
         (mean 0.8 over the two guides, so -1.28): must be found, right sign
  KEEP   effect +0.7 at both states                        no interaction: must not be found
  NULL1, NULL2  no effect anywhere                         no interaction: must not be found
  LANE   no effect anywhere, BUT its 48 h cells sit only in the half of the lanes that carry a
         4x batch increase of its targets. Controls are spread over all lanes (mean 2.5x), so
         pooling lanes would read log2(4/2.5) = +0.68 at 48 h, a spurious interaction; the
         donor-lane baseline must remove it.

Run:  python3 scripts/revision/test_interaction_mixed_model.py <dir-with-production-atlas_extract.py>
"""
from __future__ import annotations

import importlib.util
import json
import subprocess
import sys
import tempfile
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
DONORS, STATES = ("D1", "D2", "D3", "D4"), ("Rest", "Stim48hr")
REGS = {"FLIP": (0.8, -0.8), "KEEP": (0.7, 0.7), "NULL1": (0.0, 0.0), "NULL2": (0.0, 0.0),
        "LANE": (0.0, 0.0)}
N_T, N_FILL, N_NTC_PER_LANE, N_PER_GUIDE, N_LANES = 15, 150, 120, 72, 6
GUIDE_EFF = (1.0, 0.6)
SHAPE = 4.0                                   # per-cell gamma shape: NB overdispersion


def s(arr) -> np.ndarray:
    return np.array([str(x).encode() for x in arr], dtype="S")


def write_cat(g: h5py.Group, name: str, values) -> None:
    cats = sorted(set(values))
    code = {c: i for i, c in enumerate(cats)}
    grp = g.create_group(name)
    grp.attrs["encoding-type"] = "categorical"
    grp.create_dataset("categories", data=s(cats))
    grp.create_dataset("codes", data=np.array([code[v] for v in values], dtype=np.int16))


def lanes_for(donor: str, state: str) -> list[str]:
    if state == "Stim48hr":
        return [f"S{k}" for k in range(N_LANES)]
    return [f"RA{k}" for k in range(N_LANES)] if donor in ("D1", "D2") else \
        [f"RB{k}" for k in range(N_LANES)]


def build(sp: Path) -> pd.DataFrame:
    rng = np.random.default_rng(11)
    reg_ens = {g: f"ENSGREG{i:07d}" for i, g in enumerate(REGS)}
    tgt = {g: [f"ENSGT{i:02d}{k:05d}" for k in range(N_T)] for i, g in enumerate(REGS)}
    fill = [f"ENSGFILL{k:06d}" for k in range(N_FILL)]
    ids = np.array(list(reg_ens.values()) + sum(tgt.values(), []) + fill)
    G = len(ids)
    pos = {x: i for i, x in enumerate(ids)}
    lam = rng.gamma(2.0, 0.6, size=G) + 0.3                   # per-cell base rate
    # donor-specific perturbation effect (log2), sd 0.15, and a 4x batch on LANE's targets in
    # half of the 48 h lanes
    donor_dev = {(g, d): rng.normal(0, 0.15) for g in REGS for d in DONORS}
    hot = {f"S{k}" for k in range(N_LANES // 2)}
    rows = []
    for g in REGS:
        for k, t in enumerate(tgt[g]):
            rows.append({"regulator": g, "regulator_ensg": reg_ens[g], "target": f"T{g}{k}",
                         "target_ensg": t, "kind": "rev" if g == "FLIP" else "stable",
                         "lfc_Rest": REGS[g][0] if g != "LANE" else 0.01,
                         "lfc_Stim48": REGS[g][1] if g != "LANE" else 0.02,
                         "se_Rest": 0.1, "se_Stim48": 0.1, "match_id": f"{g}#{k}"})
    T = pd.DataFrame(rows)

    for d in DONORS:
        for st in STATES:
            si = STATES.index(st)
            lanes = lanes_for(d, st)
            cells = []                                         # (type, group, guide, gene, lane)
            for l in lanes:
                for c in range(N_NTC_PER_LANE):
                    cells.append(("non-targeting", "targeting single sgRNA", f"NTC_{c % 12}",
                                  "NTC", l))
            for g in REGS:
                for gi in range(2):
                    for c in range(N_PER_GUIDE):
                        if g == "LANE" and st == "Stim48hr":
                            l = sorted(hot)[rng.integers(len(hot))]   # only the batch-hot lanes
                        else:
                            l = lanes[rng.integers(len(lanes))]       # cells per unit vary
                        cells.append(("targeting", "targeting single sgRNA", f"{g}_g{gi}",
                                      reg_ens[g], l))
            perm = rng.permutation(G)
            data, indices, indptr, totals = [], [], [0], []
            for gt, gg, gid, pg, l in cells:
                mu = lam * rng.lognormal(0, 0.3)               # library size varies by cell
                if l in hot:
                    mu[[pos[t] for t in tgt["LANE"]]] *= 4.0
                if pg != "NTC":
                    g = next(k for k, v in reg_ens.items() if v == pg)
                    eff = REGS[g][si] * GUIDE_EFF[int(gid[-1])] + donor_dev[(g, d)] * (g == "FLIP")
                    mu[[pos[t] for t in tgt[g]]] *= 2.0 ** eff
                x = rng.poisson(rng.gamma(SHAPE, mu / SHAPE))
                xs = x[perm]
                nz = np.flatnonzero(xs)
                data.append(xs[nz].astype(np.float32)); indices.append(nz.astype(np.int64))
                indptr.append(indptr[-1] + nz.size); totals.append(float(x.sum()))
            n = len(cells)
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
                write_cat(obs, "lane_id", [c[4] for c in cells])
                obs.create_dataset("low_quality", data=np.zeros(n, bool))
                obs.create_dataset("total_counts", data=np.array(totals, np.float32))
                var = f.create_group("var"); var.attrs["_index"] = "_index"
                var.create_dataset("_index", data=s(ids[perm]))
                var.create_dataset("gene_name", data=s(ids[perm]))
                var.create_dataset("mt", data=np.zeros(G, bool))
    return T


def main() -> None:
    extract_dir = Path(sys.argv[1]).resolve()
    sys.path.insert(0, str(extract_dir)); sys.path.insert(0, str(HERE))
    import atlas_extract as AX
    import alt_normalisation as ru
    AX.MIN_NTC_CELLS, AX.MIN_KO_CELLS = 100, 100
    spec = importlib.util.spec_from_file_location("imm", HERE / "interaction_mixed_model_extract.py")
    imm = importlib.util.module_from_spec(spec); spec.loader.exec_module(imm)

    with tempfile.TemporaryDirectory() as t:
        sp = Path(t)
        T = build(sp)
        T.to_csv(sp / "interaction_mm.edges.csv", index=False)
        for d in DONORS:
            for st in STATES:
                imm.extract(sp, AX, T, f"{d}_{st}", sp, ru)
        U = pd.concat([pd.read_csv(p) for p in sorted(sp.glob("interaction_mm.*.units.csv.gz"))])
        C = pd.concat([pd.read_csv(p) for p in sorted(sp.glob("interaction_mm.*.counts.csv.gz"))])
        # lane structure carried through: a lane never spans two states
        assert (U.groupby("lane").state.nunique() == 1).all()
        # the trap is real: pooling lanes reads LANE's 48 h effect as about +1 log2
        tl = set(T.loc[T.regulator == "LANE", "target_ensg"])
        Uc = U.merge(C[C.target_ensg.isin(tl)].groupby("unit_id")["count"].sum().rename("y"),
                     left_on="unit_id", right_index=True, how="left").fillna({"y": 0})
        st = Uc[Uc.state == "Stim48hr"]
        pooled = np.log2((st[st.regulator == "LANE"].y.sum() / st[st.regulator == "LANE"].lib.sum())
                         / (st[st.regulator == "NTC"].y.sum() / st[st.regulator == "NTC"].lib.sum()))
        print(f"LANE, lanes pooled, 48 h: {pooled:+.2f} log2 (trap planted at +0.68, less the library-size dilution)")
        assert pooled > 0.4, pooled

        out = sp / "fit"
        subprocess.run(["Rscript", str(HERE / "interaction_mixed_model_fit.R"), str(sp), str(out),
                        "4"], check=True)
        R = pd.read_csv(str(out) + "_edges.csv.gz")
        S = json.loads(Path(str(out) + ".json").read_text())

    assert (R.status == "ok").all(), R.status.value_counts().to_dict()
    sig = R.q_inter < 0.05
    flip = R[R.regulator == "FLIP"]
    found = int(((flip.q_inter < 0.05) & flip.right_sign).sum())
    null = R[R.regulator != "FLIP"]
    fp = int((null.q_inter < 0.05).sum())
    fp_p = float((null.p_inter < 0.05).mean())
    want = -1.6 * float(np.mean(GUIDE_EFF))                  # planted, averaged over the two guides
    print(f"FLIP interaction found {found}/15, median {flip.inter.median():+.2f} (planted {want:+.2f})")
    for g in ("KEEP", "NULL1", "NULL2", "LANE"):
        d = R[R.regulator == g]
        print(f"{g:5s} q<0.05 {int((d.q_inter < 0.05).sum())}/15, median interaction "
              f"{d.inter.median():+.2f}, median rest {d.rest.median():+.2f}, stim {d.stim.median():+.2f}")
    print(f"null edges p<0.05: {fp_p:.3f}; variance at zero: {S['variance_at_zero_counts']}")
    assert found >= 13, found
    assert abs(flip.inter.median() - want) < 0.3, flip.inter.median()
    assert fp <= 2, fp
    assert fp_p <= 0.12, fp_p
    keep = R[R.regulator == "KEEP"]
    k = 0.7 * float(np.mean(GUIDE_EFF))
    assert abs(keep.rest.median() - k) < 0.25 and abs(keep.stim.median() - k) < 0.25
    lane = R[R.regulator == "LANE"]
    assert abs(lane.stim.median()) < 0.25, "donor-lane baseline did not remove the lane trap"
    assert not sig[R.regulator == "LANE"].any()
    print("controls OK: planted interaction found with the right sign and size; no interaction "
          "read from a constant effect, from no effect, or from a lane batch effect")


if __name__ == "__main__":
    main()
