#!/usr/bin/env python3
"""A1d: a same-estimator noise floor for sign reversals from disjoint donor pairs (R2.1, deciding issue).

Design written before computing: DESIGN_A1c_local_fdr_noise_reversals_2026-12-03.md (A1d section).

The deposited by-donor statistics (GWCD4i.DE_stats.by_donors.h5mu) hold the atlas authors' own
differential expression for each of the six pairs of the four donors, at rest and at 48 h. For each of
the three splits of the donors into two disjoint pairs A and B:

  within-state (noise floor): edges significant (adjusted p < 0.10) in A and in B in the SAME state,
      counted as opposite when their signs differ; no biological reversal is possible here.
  cross-state (reversals):    edges significant at rest in one pair and at 48 h in the other pair,
      counted as opposite when their signs differ; the two estimates share no donor.

Same estimator, same gate, same two-donor precision; the 617 census regulators and census targets,
trans edges only. Rates are opposite / both-significant, overall and by the weaker absolute log2 fold
change. Intervals resample regulators (2,000 draws). The noise floor applied to the 83,489 census
edges is recorded for reference only. It is NOT a bound on false reversals: a within-state comparison
cannot produce reversals caused by a single false call on an edge that is real in only one state
(design amendment of 3 December 2026), so the contrast shows excess cross-state disagreement only.

Writes data/revision/donor_pair_noise_floor.json
"""
from __future__ import annotations

import itertools
import json
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
FILE = ROOT.parent / "data/GWCD4i.DE_stats.by_donors.h5mu"
CENSUS = ROOT / "data/census/census_master_edges.csv.gz"
OUT = ROOT / "data/revision/donor_pair_noise_floor.json"
PADJ, SEED, N_BOOT = 0.10, 20261203, 2000
BINS = [0.0, 0.25, 0.5, 1.0, np.inf]
BIN_LABELS = ["<=0.25", "0.25-0.5", "0.5-1", ">1"]


def dec(a: np.ndarray) -> np.ndarray:
    return np.array([x.decode() if isinstance(x, bytes) else str(x) for x in a])


def col(g: h5py.Group, k: str) -> np.ndarray:
    x = g[k]
    if isinstance(x, h5py.Group):
        return dec(x["categories"][:])[x["codes"][:]]
    return dec(x[:]) if x.dtype.kind in "OS" else x[:]


def main() -> None:
    cen = pd.read_csv(CENSUS)
    cen = cen[~cen["is_self"].astype(bool)]
    assert len(cen) == 83489 and (cen["kind"] == "rev").sum() == 4379
    regs = sorted(cen["regulator_ensg"].unique())
    assert len(regs) == 617
    tgt = sorted(cen["target_ensg"].unique())
    reg_index = {r: i for i, r in enumerate(regs)}

    data = {}
    with h5py.File(FILE, "r") as f:
        mods = sorted(f["mod"].keys())
        assert len(mods) == 6, mods
        def vids_of(g):
            return dec(g["var"]["gene_ids"][:]) if "gene_ids" in g["var"] else dec(g["var"]["_index"][:])
        present = set(tgt)
        for m in mods:
            present &= set(vids_of(f["mod"][m]))
        n_census_targets = len(tgt)
        tgt = sorted(present)                                   # census targets measured in every pair
        print(f"census targets {n_census_targets}, measured in all six pairs {len(tgt)}", flush=True)
        for m in mods:
            g = f["mod"][m]
            vids = vids_of(g)
            vpos = {v: i for i, v in enumerate(vids)}
            cols = np.array([vpos[t] for t in tgt])
            ocond, oens = col(g["obs"], "culture_condition"), col(g["obs"], "target_contrast")
            arr = {}
            for cond in ("Rest", "Stim48hr"):
                rows = {}
                for ri in np.flatnonzero((ocond == cond) & np.isin(oens, regs)):
                    rows.setdefault(oens[ri], int(ri))          # first contrast per regulator
                have = sorted(rows, key=lambda r: rows[r])
                ridx = np.array([rows[r] for r in have])
                order = np.argsort(cols)
                inv = np.empty_like(order); inv[order] = np.arange(len(order))
                L = g["layers"]["log_fc"][ridx, :][:, cols[order]][:, inv].astype(np.float32)
                A = g["layers"]["adj_p_value"][ridx, :][:, cols[order]][:, inv].astype(np.float32)
                LF = np.full((len(regs), len(tgt)), np.nan, np.float32)
                AD = np.full((len(regs), len(tgt)), np.nan, np.float32)
                ii = np.array([reg_index[r] for r in have])
                LF[ii], AD[ii] = L, A
                arr[cond] = (LF, AD)
            data[m] = arr
            n_both = int(np.sum(np.isfinite(arr["Rest"][0]).any(1) & np.isfinite(arr["Stim48hr"][0]).any(1)))
            print(f"[{m}] regulators with both states: {n_both}", flush=True)
            assert n_both >= 600, (m, n_both)

    # self edges: the regulator's own gene as target
    tpos = {t: j for j, t in enumerate(tgt)}
    self_mask = np.zeros((len(regs), len(tgt)), bool)
    for r, i in reg_index.items():
        if r in tpos:
            self_mask[i, tpos[r]] = True

    pairs = [set(m.split("_")) for m in mods]
    splits = [(a, b) for a, b in itertools.combinations(mods, 2) if set(a.split("_")).isdisjoint(b.split("_"))]
    assert len(splits) == 3, splits
    print("disjoint splits:", splits, flush=True)

    nb = len(BIN_LABELS)
    # per regulator, per comparison kind, per bin: [both-significant, opposite]
    acc = {k: np.zeros((len(regs), nb, 2)) for k in ("within", "cross", "same_pair")}

    def add(kind: str, l1, a1, l2, a2) -> None:
        sig = (a1 < PADJ) & (a2 < PADJ) & np.isfinite(l1) & np.isfinite(l2) & ~self_mask
        opp = sig & (np.sign(l1) != np.sign(l2))
        weak = np.minimum(np.abs(l1), np.abs(l2))
        b = np.clip(np.digitize(np.nan_to_num(weak), BINS) - 1, 0, nb - 1)
        for k in range(nb):
            inb = b == k
            acc[kind][:, k, 0] += (sig & inb).sum(1)
            acc[kind][:, k, 1] += (opp & inb).sum(1)

    for a, b in splits:
        A, B = data[a], data[b]
        for cond in ("Rest", "Stim48hr"):                       # within state, disjoint pairs
            add("within", *A[cond], *B[cond])
        add("cross", *A["Rest"], *B["Stim48hr"])                 # across states, disjoint pairs
        add("cross", *B["Rest"], *A["Stim48hr"])
    for m in mods:                                               # census-like, two donors, same pair
        add("same_pair", *data[m]["Rest"], *data[m]["Stim48hr"])

    def rates(idx: np.ndarray) -> dict:
        out = {}
        for kind, x in acc.items():
            s = x[idx].sum(0)
            out[kind] = {"both": s[:, 0].sum(), "opp": s[:, 1].sum(),
                         "rate": s[:, 1].sum() / s[:, 0].sum(),
                         "by_bin": {BIN_LABELS[k]: (s[k, 1] / s[k, 0] if s[k, 0] else np.nan) for k in range(nb)},
                         "n_by_bin": {BIN_LABELS[k]: int(s[k, 0]) for k in range(nb)}}
        return out

    allr = np.arange(len(regs))
    obs = rates(allr)
    rng = np.random.default_rng(SEED)
    boot = [rates(rng.integers(0, len(regs), len(regs))) for _ in range(N_BOOT)]

    def ci(fn) -> list:
        v = np.array([fn(x) for x in boot], float)
        v = v[np.isfinite(v)]
        return [float(np.quantile(v, 0.025)), float(np.quantile(v, 0.975))]

    res = {"overall": {
        "within_state_rate": float(obs["within"]["rate"]), "within_ci95": ci(lambda r: r["within"]["rate"]),
        "cross_state_rate": float(obs["cross"]["rate"]), "cross_ci95": ci(lambda r: r["cross"]["rate"]),
        "difference": float(obs["cross"]["rate"] - obs["within"]["rate"]),
        "difference_ci95": ci(lambda r: r["cross"]["rate"] - r["within"]["rate"]),
        "within_both_significant": int(obs["within"]["both"]), "within_opposite": int(obs["within"]["opp"]),
        "cross_both_significant": int(obs["cross"]["both"]), "cross_opposite": int(obs["cross"]["opp"]),
        "same_pair_rate": float(obs["same_pair"]["rate"]),
        "same_pair_both_significant": int(obs["same_pair"]["both"]), "same_pair_opposite": int(obs["same_pair"]["opp"]),
    }}
    res["by_weaker_lfc"] = {}
    for lab in BIN_LABELS:
        res["by_weaker_lfc"][lab] = {
            "within_rate": float(obs["within"]["by_bin"][lab]), "within_n": obs["within"]["n_by_bin"][lab],
            "cross_rate": float(obs["cross"]["by_bin"][lab]), "cross_n": obs["cross"]["n_by_bin"][lab],
            "difference": float(obs["cross"]["by_bin"][lab] - obs["within"]["by_bin"][lab]),
            "difference_ci95": ci(lambda r, l=lab: r["cross"]["by_bin"][l] - r["within"]["by_bin"][l]),
        }
    # projection to the census: noise floor x census edges, overall and bin by bin on census magnitudes
    cmag = np.minimum(cen["lfc_Rest"].abs(), cen["lfc_Stim48"].abs()).to_numpy()
    cbin = np.clip(np.digitize(cmag, BINS) - 1, 0, nb - 1)
    proj_bin = sum(obs["within"]["by_bin"][BIN_LABELS[k]] * (cbin == k).sum() for k in range(nb))
    res["census_projection"] = {
        "census_edges": 83489, "census_reversals": 4379,
        "projection_within_rate_x_census_edges_not_a_bound": float(obs["within"]["rate"] * 83489),
        "projection_bin_matched_not_a_bound": float(proj_bin),
        "note": "reference only, NOT bounds on false reversals: single false calls on edges real in one state are not represented",
    }
    out = {"_what": "A1d: within-state (noise) vs cross-state opposite-sign rates between disjoint donor pairs",
           "design": "DESIGN_A1c_local_fdr_noise_reversals_2026-12-03.md (A1d)", "file": FILE.name,
           "padj": PADJ, "seed": SEED, "n_boot": N_BOOT, "splits": [list(s) for s in splits],
           "n_regulators": len(regs), "n_targets": len(tgt), "n_census_targets": n_census_targets, "results": res}
    OUT.write_text(json.dumps(out, indent=1, default=float))
    print(json.dumps(res, indent=1, default=float))


if __name__ == "__main__":
    main()
