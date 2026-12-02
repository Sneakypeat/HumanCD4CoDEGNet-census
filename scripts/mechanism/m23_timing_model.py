#!/usr/bin/env python3
"""M23: timing model, as pre-specified in PRESPEC_mechanism_M22_M24.md (refuses to run if changed).

Displacement of each census regulator along the activation trajectory, per state: weighted least
squares (1/lfcSE^2) of its atlas log2FC on the frozen GSE140244 slope (Rest: slope_rest 0->8 h;
Stim48hr: slope_48 24->72 h), with one intercept per gene-level expression stratum (5 x 5 quintiles
of median baseMean in Rest and Stim48hr across census regulators), fitted only on genes that are NOT
census edges of that regulator. Census edges are then predicted out of sample:
pred_s = displacement_r,s x slope_g,s.
  P1  excess reversal rate, P(reversal | predicted flip) - P(reversal | no predicted flip)
  P2  orientation concordance among reversals, sign(pred_48 - pred_Rest) vs observed gained/lost
Null A: (reversal, orientation) labels shuffled within regulator, B = 10,000.
Null B: (slope_rest, slope_48) pairs shuffled across genes within quartiles of the 0->48 h change,
displacements re-estimated each time, B = 1,000.
H1 supported only if P1 > 0 and P2 > 0.5 each beat both nulls at one-sided p < 0.025.

Writes data/mechanism/m23_timing_model.json, m23_timing_model_regulators.tsv and
m23_timing_model_nulls.npz (null draws, for the Supplementary Figure S6 panels)
"""
from __future__ import annotations

import hashlib
import json
import sys
import time
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT / "scripts"), str(ROOT / "scripts/analysis")]
from arce_protein_rna_concordance import ZHU, categorical  # noqa: E402

PRESPEC = ROOT / "docs/prereg/PRESPEC_mechanism_M22_M24.md"
SEAL = ROOT / "docs/prereg/PRESPEC_mechanism_M22_M24.sha256"
CENSUS = ROOT / "data/census/census_master_edges.csv.gz"
FEATURES = ROOT / "data/mechanism/gse140244_trajectory_features.tsv"
OUT = ROOT / "data/mechanism/m23_timing_model.json"
OUT_REG = ROOT / "data/mechanism/m23_timing_model_regulators.tsv"
OUT_NULLS = ROOT / "data/mechanism/m23_timing_model_nulls.npz"   # columns: P1, P2
SEED, B_A, B_B = 20261024, 10000, 1000
STATES = ("Rest", "Stim48hr")
SLOPE = {"Rest": "slope_rest", "Stim48hr": "slope_48"}


def check_seal() -> str:
    got = hashlib.sha256(PRESPEC.read_bytes()).hexdigest()
    if got != SEAL.read_text().split()[0]:
        raise SystemExit("PRESPEC_mechanism_M22_M24.md changed after sealing")
    return got


class Displacement:
    """Stratified WLS slope per regulator, vectorised so the slope vector can be swapped cheaply."""

    def __init__(self, Y: np.ndarray, W: np.ndarray, strata: np.ndarray):
        K = strata.max() + 1
        self.S = np.zeros((len(strata), K)); self.S[np.arange(len(strata)), strata] = 1
        self.W, self.WY = W, W * np.nan_to_num(Y)
        self.Sw = W @ self.S
        self.Swy = self.WY @ self.S
        self.ok = self.Sw > 0

    def fit(self, x: np.ndarray) -> np.ndarray:
        Sx, Sxx = self.S * x[:, None], self.S * (x ** 2)[:, None]
        Swx, Swxx, Swxy = self.W @ Sx, self.W @ Sxx, self.WY @ Sx
        with np.errstate(divide="ignore", invalid="ignore"):
            cxx = np.where(self.ok, Swxx - Swx ** 2 / self.Sw, 0).sum(1)
            cxy = np.where(self.ok, Swxy - Swx * self.Swy / self.Sw, 0).sum(1)
            return cxy / cxx


def stats(pr: np.ndarray, p8: np.ndarray, rev: np.ndarray, gained: np.ndarray) -> tuple[float, float]:
    flip = np.sign(pr) != np.sign(p8)
    p1 = rev[flip].mean() - rev[~flip].mean()
    pred_gained = (p8 - pr) > 0
    p2 = (pred_gained[rev] == gained[rev]).mean()
    return float(p1), float(p2)


def main() -> None:
    seal = check_seal()
    t0 = time.time()
    rng = np.random.default_rng(SEED)
    feats = pd.read_csv(FEATURES, sep="\t").set_index("ensg")
    e = pd.read_csv(CENSUS, usecols=["regulator", "regulator_ensg", "target_ensg", "is_self", "kind", "direction"])
    e = e[~e["is_self"]].copy()
    regs = sorted(e["regulator_ensg"].unique())

    with h5py.File(ZHU, "r") as f:
        var = categorical(f["var"], "gene_ids").astype(str)
        tc = categorical(f["obs"], "target_contrast").astype(str)
        cond = categorical(f["obs"], "culture_condition").astype(str)
        row = {(t, c): i for i, (t, c) in enumerate(zip(tc, cond))}
        genes = np.array([g for g in var if g in feats.index])
        cols = np.array([i for i, g in enumerate(var) if g in feats.index])
        data = {}
        for s in STATES:
            idx = np.array([row[(r, s)] for r in regs]); order = np.argsort(idx); inv = np.argsort(order)
            data[s] = {k: f[f"layers/{k}"][idx[order], :][inv][:, cols] for k in ("log_fc", "lfcSE", "baseMean")}
    gpos = {g: k for k, g in enumerate(genes)}
    rpos = {r: k for k, r in enumerate(regs)}

    # gene-level strata: quintiles of median baseMean per state, 5 x 5
    q = {}
    for s in STATES:
        med = np.nanmedian(data[s]["baseMean"], axis=0)
        q[s] = pd.qcut(np.log1p(med), 5, labels=False).astype(int)
    strata = q["Rest"] * 5 + q["Stim48hr"]

    # exclusion mask: each regulator's census targets and its own gene
    excl = np.zeros((len(regs), len(genes)), bool)
    for r, t in zip(e["regulator_ensg"], e["target_ensg"]):
        if t in gpos: excl[rpos[r], gpos[t]] = True
    for r in regs:
        if r in gpos: excl[rpos[r], gpos[r]] = True

    models = {}
    for s in STATES:
        Y, SE = data[s]["log_fc"], data[s]["lfcSE"]
        ok = np.isfinite(Y) & np.isfinite(SE) & (SE > 0) & ~excl
        W = np.where(ok, 1.0 / np.where(ok, SE, 1.0) ** 2, 0.0)
        models[s] = Displacement(np.where(ok, Y, 0.0), W, strata)
    x = {s: feats.loc[genes, SLOPE[s]].to_numpy() for s in STATES}
    tau = {s: models[s].fit(x[s]) for s in STATES}

    # score census edges whose target has slopes
    sc = e[e["target_ensg"].isin(gpos)].copy()
    ri = sc["regulator_ensg"].map(rpos).to_numpy(); gi = sc["target_ensg"].map(gpos).to_numpy()
    rev = sc["kind"].eq("rev").to_numpy(); gained = sc["direction"].eq("gained_on_activation").to_numpy()
    good = np.isfinite(tau["Rest"][ri]) & np.isfinite(tau["Stim48hr"][ri])
    ri, gi, rev, gained = ri[good], gi[good], rev[good], gained[good]

    def predict(tr, t8, xr, x8):
        return tr[ri] * xr[gi], t8[ri] * x8[gi]
    pr, p8 = predict(tau["Rest"], tau["Stim48hr"], x["Rest"], x["Stim48hr"])
    obs_p1, obs_p2 = stats(pr, p8, rev, gained)
    print(f"[M23] {len(regs)} regulators, {len(genes):,} genes; scored {len(ri):,} census edges "
          f"({rev.sum():,} reversals); P1 {obs_p1:+.4f}, P2 {obs_p2:.4f}  ({time.time()-t0:.0f}s)")

    # Null A: labels shuffled within regulator
    order = np.argsort(ri, kind="stable"); grp = ri[order]
    nullA = np.empty((B_A, 2))
    for b in range(B_A):
        sh = order[np.lexsort((rng.random(len(order)), grp))]
        rv, gn = np.empty_like(rev), np.empty_like(gained)
        rv[order], gn[order] = rev[sh], gained[sh]
        nullA[b] = stats(pr, p8, rv, gn)
    # Null B: slope pairs shuffled within quartiles of the 0->48 h change, displacement re-estimated
    net = (feats.loc[genes, "logcpm_48h"] - feats.loc[genes, "logcpm_00h"]).to_numpy()
    nq = pd.qcut(net, 4, labels=False).astype(int)
    blocks = [np.flatnonzero(nq == k) for k in range(4)]
    nullB = np.empty((B_B, 2))
    for b in range(B_B):
        perm = np.arange(len(genes))
        for blk in blocks:
            perm[blk] = rng.permutation(blk)
        xr, x8 = x["Rest"][perm], x["Stim48hr"][perm]
        tr, t8 = models["Rest"].fit(xr), models["Stim48hr"].fit(x8)
        a, c = predict(tr, t8, xr, x8)
        nullB[b] = stats(a, c, rev, gained)
        if (b + 1) % 200 == 0:
            print(f"      Null B {b + 1}/{B_B} ({time.time()-t0:.0f}s)")

    def p_one(null, obs):
        return float((1 + np.sum(null >= obs)) / (len(null) + 1))
    res = {"P1_excess_reversal_rate": {"observed": obs_p1,
                                       "nullA_mean": float(nullA[:, 0].mean()), "nullA_p": p_one(nullA[:, 0], obs_p1),
                                       "nullB_mean": float(nullB[:, 0].mean()), "nullB_p": p_one(nullB[:, 0], obs_p1)},
           "P2_orientation_concordance": {"observed": obs_p2,
                                          "nullA_mean": float(nullA[:, 1].mean()), "nullA_p": p_one(nullA[:, 1], obs_p2),
                                          "nullB_mean": float(nullB[:, 1].mean()), "nullB_p": p_one(nullB[:, 1], obs_p2)}}
    supported = (obs_p1 > 0 and obs_p2 > 0.5
                 and all(res[k][n] < 0.025 for k in res for n in ("nullA_p", "nullB_p")))
    flips = int(np.sum(np.sign(tau["Rest"]) != np.sign(tau["Stim48hr"])))
    pd.DataFrame({"regulator_ensg": regs, "displacement_Rest": tau["Rest"],
                  "displacement_Stim48hr": tau["Stim48hr"]}).to_csv(OUT_REG, sep="\t", index=False)
    out = {"_what": "M23 timing model, pre-specified", "prespec_sha256": seal, "seed": SEED,
           "n_regulators": len(regs), "n_genes": int(len(genes)), "scored_edges": int(len(ri)),
           "scored_reversals": int(rev.sum()), "B_nullA": B_A, "B_nullB": B_B, "statistics": res,
           "regulators_with_displacement_sign_flip_descriptive": flips,
           "decision": "H1 SUPPORTED: timing predicts which edges reverse and their orientation"
                       if supported else "H1 NOT SUPPORTED by the pre-specified rule",
           "runtime_s": round(time.time() - t0)}
    OUT.write_text(json.dumps(out, indent=1, default=float))
    np.savez_compressed(OUT_NULLS, nullA=nullA, nullB=nullB, observed=np.array([obs_p1, obs_p2]))
    print(json.dumps(out, indent=1, default=float))


if __name__ == "__main__":
    main()
