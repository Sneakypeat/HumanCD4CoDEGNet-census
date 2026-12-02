#!/usr/bin/env python3
"""B9, stage 1 of 2: pseudobulks for the perturbation-by-activation interaction model (R3 major 1).

Reviewer 3 asked for "a formal perturbation-by-activation interaction model using donor-aware
pseudobulk data wherever feasible, with effects for donor, guide, condition and batch", and for the
number of reversals significant at interaction-level FDR < 0.05. The census effects are per-state
DESeq2 coefficients; the interaction contrast already reported (interaction_contrast_census.py) is
built from those two coefficients. This model goes back to the raw single-cell counts instead.

Batch structure, measured on the atlas before anything was designed (mini obs export, analysed
cells): 71 sequencing lanes, and EVERY lane carries cells of ONE activation state only.
  * 23 lanes hold D1 + D2 resting cells, 24 hold D3 + D4 resting cells,
  * 24 hold all four donors' 48 h cells.
So lane is crossed with donor within a state but nested in state. Consequences for the model:
  * lane CAN be a batch term, and every guide is present in every lane of its state (pooled screen),
    so the perturbation contrast can be made inside each lane;
  * the state main effect is NOT separable from lane: it is absorbed by the lane terms. It is not
    the quantity tested, the perturbation-by-state interaction is, and that stays identifiable
    because perturbed and control cells share every lane.

Unit of analysis (the pseudobulk): one guide, in one donor, in one lane. Perturbed units are the
regulator's own guides; control units pool the non-targeting cells of that donor and lane, which
is how the published pipeline treats controls. Per unit: number of cells, summed total UMI (the
offset) and summed raw counts for every target the model will test.

Edges tested, fixed here before any model is fitted: all 4,379 census reversals, and for each
reversal one stable edge of the SAME regulator, nearest on weaker-endpoint |log2FC| (the matching
axis used throughout the paper), drawn without replacement, hardest-to-match first. Two regulators
have fewer stable edges than reversals, so 3 reversals go unmatched.

Cell selection and every structural check come from the production atlas_extract.py, imported;
row reading and gene re-keying are reused from alt_normalisation.py (B8). Gene order differs by
shard, so every column is re-keyed through the shard's own var index.

One SLURM array task per shard (--shard D1_Rest ...). Writes, per shard:
  interaction_mm.<shard>.units.csv.gz   unit_id, regulator, guide, donor, state, lane, n_cells, lib
  interaction_mm.<shard>.counts.csv.gz  unit_id, target_ensg, count   (nonzero only)
  interaction_mm.<shard>.edges.csv     the tested edges with their match id (identical in all
                                        eight; the fit asserts that)
Stage 2 is interaction_mixed_model_fit.R.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

DONORS = ("D1", "D2", "D3", "D4")
STATES = ("Rest", "Stim48hr")
NTC = "NTC"


def weaker(d: pd.DataFrame) -> pd.Series:
    return np.minimum(d.lfc_Rest.abs(), d.lfc_Stim48.abs())


def select_edges(E: pd.DataFrame) -> pd.DataFrame:
    """All reversals plus one magnitude-matched stable edge of the same regulator per reversal."""
    rev, stab = E[E.kind == "rev"], E[E.kind == "stable"]
    rows = []
    for reg, R in rev.groupby("regulator", sort=True):
        R = R.assign(w=weaker(R)).sort_values(["w", "target_ensg"], ascending=[False, True])
        S = stab[stab.regulator == reg]
        S = S.assign(w=weaker(S)).sort_values("target_ensg")
        for k, (_, e) in enumerate(R.iterrows()):
            mid = f"{reg}#{k}"
            rows.append(e.to_dict() | {"match_id": mid})
            if S.empty:
                continue
            j = (S.w - e.w).abs().idxmin()                 # ties resolve to first in ENSG order
            rows.append(S.loc[j].to_dict() | {"match_id": mid})
            S = S.drop(j)
    T = pd.DataFrame(rows).drop(columns="w")
    return T


def extract(data: Path, AX, T: pd.DataFrame, shard: str, out_dir: Path, ru) -> None:
    donor, state = shard.split("_")
    assert donor in DONORS and state in STATES, shard
    reg_ensg = dict(zip(T.regulator, T.regulator_ensg))
    regs = sorted(reg_ensg)
    union = sorted(T.target_ensg.unique())
    with h5py.File(data / f"{shard}.assigned_guide.h5ad", "r") as h:
        vids = ru.var_index(h, AX)
        n_var = len(vids)
        col_of = pd.Series(np.arange(n_var), index=vids)
        assert col_of.index.is_unique
        missing = set(union) - set(vids)
        assert not missing, f"{len(missing)} tested targets absent from {shard}"
        # shard column -> position in the union list (-1 if not tested); gene order differs by
        # shard, so this is rebuilt from THIS shard's var index
        col_to_union = np.full(n_var, -1)
        col_to_union[col_of.loc[union].to_numpy()] = np.arange(len(union))
        # per regulator: shard column -> position in that regulator's own target list
        tg_of = {g: sorted(T.loc[T.regulator == g, "target_ensg"].unique()) for g in regs}
        col_to_reg = {}
        for g in regs:
            m = np.full(n_var, -1)
            m[col_of.loc[tg_of[g]].to_numpy()] = np.arange(len(tg_of[g]))
            col_to_reg[g] = m

        indptr = h["X/indptr"][:]
        n_obs = len(indptr) - 1
        sel = AX.cell_selection(h, donor, state, n_obs)
        pert = AX.read_categorical(h, "perturbed_gene_id")
        lane = AX.read_categorical(h, "lane_id")
        total = h["obs/total_counts"][:].astype(np.float64)
        guide = sel["guides"][np.maximum(sel["guide_col"], 0)]
        lanes = sorted(np.unique(lane[sel["analysed"]]))
        lane_ix = {l: i for i, l in enumerate(lanes)}

        units, counts = [], []
        # controls: one unit per lane, all non-targeting guides pooled
        ntc_rows = np.flatnonzero(sel["is_ntc"])
        acc = np.zeros((len(lanes), len(union)))
        n_c = np.zeros(len(lanes), dtype=np.int64)
        lib = np.zeros(len(lanes))
        for r, idx, val in ru.read_rows(h, indptr, ntc_rows):
            li = lane_ix[lane[r]]
            u = col_to_union[idx]
            k = u >= 0
            acc[li, u[k]] += val[k]                         # indices unique within a CSR row
            n_c[li] += 1
            lib[li] += total[r]
        assert n_c.sum() == len(ntc_rows)
        for l, li in lane_ix.items():
            if n_c[li] == 0:
                continue
            uid = f"{NTC}|{NTC}|{shard}|{l}"
            units.append((uid, NTC, NTC, donor, state, l, int(n_c[li]), float(lib[li])))
            nz = np.flatnonzero(acc[li])
            counts.append(pd.DataFrame({"unit_id": uid, "target_ensg": np.array(union)[nz],
                                        "count": acc[li, nz].round().astype(np.int64)}))

        # perturbed: one unit per (guide, lane) for each regulator
        ens_to_reg = {e: g for g, e in reg_ensg.items()}
        is_reg = sel["is_ko"] & np.isin(pert, list(ens_to_reg))
        rows = np.flatnonzero(is_reg)
        acc_r: dict[tuple, np.ndarray] = {}
        meta: dict[tuple, list] = {}
        for r, idx, val in ru.read_rows(h, indptr, rows):
            g = ens_to_reg[pert[r]]
            key = (g, guide[r], lane[r])
            if key not in acc_r:
                acc_r[key] = np.zeros(len(tg_of[g]))
                meta[key] = [0, 0.0]
            p = col_to_reg[g][idx]
            k = p >= 0
            acc_r[key][p[k]] += val[k]
            meta[key][0] += 1
            meta[key][1] += total[r]
        assert sum(m[0] for m in meta.values()) == len(rows)
        for (g, gd, l), v in acc_r.items():
            assert sel["guide_gene"][gd] == reg_ensg[g], (g, gd)
            uid = f"{g}|{gd}|{shard}|{l}"
            units.append((uid, g, gd, donor, state, l, meta[(g, gd, l)][0], meta[(g, gd, l)][1]))
            nz = np.flatnonzero(v)
            counts.append(pd.DataFrame({"unit_id": uid, "target_ensg": np.array(tg_of[g])[nz],
                                        "count": v[nz].round().astype(np.int64)}))

    U = pd.DataFrame(units, columns=["unit_id", "regulator", "guide", "donor", "state", "lane",
                                     "n_cells", "lib"])
    assert U.unit_id.is_unique
    C = pd.concat(counts, ignore_index=True)
    U.to_csv(out_dir / f"interaction_mm.{shard}.units.csv.gz", index=False)
    C.to_csv(out_dir / f"interaction_mm.{shard}.counts.csv.gz", index=False)
    print(f"[{shard}] lanes {len(lanes)}; control cells {int(n_c.sum())} in {int((n_c > 0).sum())} "
          f"units; regulator cells {len(rows)} in {len(acc_r)} units "
          f"({U[U.regulator != NTC].regulator.nunique()} regulators); count rows {len(C)}",
          flush=True)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", required=True)
    ap.add_argument("--extract-dir", required=True, help="dir holding the production atlas_extract.py")
    ap.add_argument("--edges", required=True, help="census_master_edges.csv.gz")
    ap.add_argument("--shard", required=True, help="e.g. D1_Rest")
    ap.add_argument("--out-dir", required=True)
    a = ap.parse_args()

    sys.path.insert(0, a.extract_dir)
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import atlas_extract as AX          # noqa: E402  production cell selection
    import alt_normalisation as ru      # noqa: E402  B8 row reader and var index

    E = pd.read_csv(a.edges)
    E = E[~E.is_self.astype(bool)].copy()
    assert len(E) == 83489 and int((E.kind == "rev").sum()) == 4379
    assert int((E.kind == "stable").sum()) == 79110
    T = select_edges(E)
    n_rev, n_stab = int((T.kind == "rev").sum()), int((T.kind == "stable").sum())
    assert n_rev == 4379 and T.regulator.nunique() == 324, (n_rev, T.regulator.nunique())
    assert n_stab == 4376, n_stab                       # 2 regulators are 3 stable edges short
    out = Path(a.out_dir)
    T.to_csv(out / f"interaction_mm.{a.shard}.edges.csv", index=False)   # one per task: no write race
    print(f"tested edges: {n_rev} reversals + {n_stab} matched stable, {T.regulator.nunique()} "
          f"regulators, {T.target_ensg.nunique()} targets", flush=True)
    extract(Path(a.data), AX, T, a.shard, out, ru)


if __name__ == "__main__":
    main()
