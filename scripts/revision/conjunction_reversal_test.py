#!/usr/bin/env python3
"""A1f: conjunction (intersection-union) test for opposite true signs (R2.1, Reviewer 2's deciding issue).

Design: DESIGN_A1f_conjunction_reversal_test_2026-12-04.md, written before this script was run.

Per regulator-target pair, from the deposited Wald z-scores (z = log_fc / lfcSE):
  one-sided p   p_s_pos = 1 - Phi(z_s),  p_s_neg = Phi(z_s)              (s = Rest, Stim48hr)
  lost          p_lost   = max(p_R_pos, p_S_neg)     true b_R > 0 and b_S < 0
  gained        p_gained = max(p_R_neg, p_S_pos)     true b_R < 0 and b_S > 0
  combined      p_conj   = min(1, 2 min(p_lost, p_gained))   (Bonferroni over the two orientations)
  FDR           Benjamini-Hochberg over every pair of the universe (q < 0.10 primary, 0.05 secondary);
                Benjamini-Yekutieli as the dependence-robust sensitivity.

Validity rests on one assumption: the one-sided null p-values of the published estimator are valid.

Order of work: (1) known-truth simulation of the exact procedure under every class of the composite
null, with dependence; the script exits before reading real data if any gating scenario fails;
(2) the deposited statistics, with the census guard (83,489 edges, 4,379 reversals reproduced exactly).

Writes data/revision/conjunction_reversal_test.json,
       data/revision/conjunction_reversal_edges.csv.gz (the 4,379 census reversals),
       data/revision/conjunction_reversal_outside_census.csv.gz (discoveries outside the census).
Run:   python3 scripts/run_memory_guarded.py --job-kind bounded-audit --estimated-peak-gib 2.5 \
           --timeout-seconds 3600 -- python3 scripts/revision/conjunction_reversal_test.py
       (--smoke: tiny simulation-only plumbing check; reads no real data and writes nothing)
"""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
import time
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import scipy
from scipy.stats import norm

ROOT = Path(__file__).resolve().parents[2]
DE = ROOT.parent / "data/GWCD4i.DE_stats.h5ad"
CENSUS = ROOT / "data/census/census_master_edges.csv.gz"
OUT_JSON = ROOT / "data/revision/conjunction_reversal_test.json"
OUT_EDGES = ROOT / "data/revision/conjunction_reversal_edges.csv.gz"
OUT_OUTSIDE = ROOT / "data/revision/conjunction_reversal_outside_census.csv.gz"
DESIGN = "DESIGN_A1f_conjunction_reversal_test_2026-12-04.md"
STATES = ("Rest", "Stim48hr")
CENSUS_ALPHA = 0.10
LEVELS = (0.10, 0.05)
C_SENS = (1.1, 1.2)
SEED = 20261204
TOP_REGS = ("CCNC", "TADA2B", "SGF29", "SUPT7L", "TAF6L", "SUPT20H", "TADA1")
ASSUMPTION = ("The one-sided p-values computed from the atlas authors' deposited DESeq2 Wald z-scores are valid "
              "under the null: at a true effect of zero, z is no more dispersed than N(0, 1), and z shifts "
              "monotonically with the true effect. This is not tested by these data.")

# ---------------------------------------------------------------- the procedure (used on simulated and real data)


def conjunction(zR: np.ndarray, zS: np.ndarray) -> tuple:
    """Orientation-wise intersection-union p-values, Bonferroni-combined over the two orientations."""
    p_lost = np.maximum(norm.sf(zR), norm.sf(-zS))      # b_R > 0 and b_S < 0
    p_gained = np.maximum(norm.sf(-zR), norm.sf(zS))    # b_R < 0 and b_S > 0
    p = np.minimum(1.0, 2.0 * np.minimum(p_lost, p_gained))
    return p, p_lost, p_gained, p_lost < p_gained       # last: claimed orientation is "lost"


def bh(p: np.ndarray) -> np.ndarray:
    n = len(p)
    o = np.argsort(p, kind="stable")
    adj = np.empty(n)
    adj[o] = np.minimum.accumulate((p[o] * n / np.arange(1, n + 1))[::-1])[::-1]
    return np.minimum(adj, 1.0)


def by_from_bh(q_bh: np.ndarray) -> np.ndarray:
    """Benjamini-Yekutieli adjusted p-values: BH adjusted p times sum_{i<=m} 1/i."""
    return np.minimum(1.0, q_bh * np.sum(1.0 / np.arange(1, len(q_bh) + 1)))


# ---------------------------------------------------------------- known-truth validation

N_REG, N_TGT = 617, 5000
# class probabilities: both null, rest only, 48 h only, same sign, small same sign, true reversal
MIX = {
    "G1_reviewer_mechanism": (0.70, 0.12, 0.12, 0.03, 0.01, 0.02),
    "G2_same_sign_heavy":    (0.45, 0.05, 0.05, 0.20, 0.23, 0.02),
    "G3_sparse":             (0.93, 0.02, 0.02, 0.022, 0.005, 0.003),
    "G4_heterogeneous":      (0.70, 0.06, 0.08, 0.10, 0.05, 0.01),
    "G5_strong_dependence":  (0.70, 0.06, 0.08, 0.10, 0.05, 0.01),
    "G6_no_reversals":       (0.71, 0.06, 0.08, 0.10, 0.05, 0.00),
}
DEP_DEFAULT = {"rho_e": 0.2, "w_c": 0.2, "rho_c": 0.3, "w_r": 0.05, "rho_u": 0.3}
DEP_STRONG = {"rho_e": 0.5, "w_c": 0.4, "rho_c": 0.5, "w_r": 0.10, "rho_u": 0.5}
SCEN = {  # mixture, heterogeneous regulators, dependence, replicates
    "G1_reviewer_mechanism": (False, DEP_DEFAULT, 20),
    "G2_same_sign_heavy":    (False, DEP_DEFAULT, 20),
    "G3_sparse":             (False, DEP_DEFAULT, 20),
    "G4_heterogeneous":      (True, DEP_DEFAULT, 20),
    "G5_strong_dependence":  (True, DEP_STRONG, 20),
    "G6_no_reversals":       (True, DEP_STRONG, 200),
}
STRESS_SD, STRESS_REPS = 1.15, 20
MIN_DISCOVERIES = 50


def corr_pair(rng: np.random.Generator, shape, rho: float) -> tuple:
    x1 = rng.standard_normal(shape)
    return x1, rho * x1 + np.sqrt(1.0 - rho ** 2) * rng.standard_normal(shape)


def simulate(rng: np.random.Generator, mix, hetero: bool, dep: dict, n_reg: int, n_tgt: int,
             noise_sd: float = 1.0) -> tuple:
    """Simulated screen: true means (SE units) and observed z in both states, with dependence."""
    mix = np.asarray(mix, float)
    if hetero:
        s = rng.gamma(0.5, 2.0, n_reg)
        nonnull = mix[None, 1:] * s[:, None]
        nonnull *= np.minimum(1.0, 0.9 / np.maximum(nonnull.sum(1, keepdims=True), 1e-12))
        k = rng.lognormal(0.0, 0.4, n_reg)
    else:
        nonnull = np.repeat(mix[None, 1:], n_reg, axis=0)
        k = np.ones(n_reg)
    cum = np.cumsum(np.column_stack([1.0 - nonnull.sum(1), nonnull]), axis=1)
    u = rng.random((n_reg, n_tgt))
    cls = np.zeros((n_reg, n_tgt), np.int8)
    for c in range(5):
        cls += (u >= cum[:, c][:, None])
    del u
    sgn = rng.choice(np.array([-1.0, 1.0]), (n_reg, n_tgt))
    m1 = 0.5 + rng.gamma(1.0, 2.0, (n_reg, n_tgt))
    m2 = 0.5 + rng.gamma(1.0, 2.0, (n_reg, n_tgt))
    a = rng.uniform(0.2, 2.0, (n_reg, n_tgt))
    b = rng.uniform(0.2, 2.0, (n_reg, n_tgt))
    muR = np.select([cls == 1, cls == 3, cls == 4, cls == 5], [m1, m1, a, m1], 0.0) * sgn * k[:, None]
    muS = np.select([cls == 2, cls == 3, cls == 4, cls == 5], [m2, m2, b, -m2], 0.0) * sgn * k[:, None]
    del sgn, m1, m2, a, b
    a2 = 1.0 - dep["w_c"] - dep["w_r"]
    eR, eS = corr_pair(rng, (n_reg, n_tgt), dep["rho_e"])
    cR, cS = corr_pair(rng, n_tgt, dep["rho_c"])
    uR, uS = corr_pair(rng, n_reg, dep["rho_u"])
    zR = muR + noise_sd * (np.sqrt(a2) * eR + np.sqrt(dep["w_c"]) * cR[None, :] + np.sqrt(dep["w_r"]) * uR[:, None])
    zS = muS + noise_sd * (np.sqrt(a2) * eS + np.sqrt(dep["w_c"]) * cS[None, :] + np.sqrt(dep["w_r"]) * uS[:, None])
    return zR.ravel(), zS.ravel(), muR.ravel(), muS.ravel(), cls.ravel()


def evaluate(zR, zS, muR, muS) -> dict:
    """Apply exactly the planned procedure; a claim is false unless the true signs are opposite in the
    claimed orientation."""
    p, _, _, lost = conjunction(zR, zS)
    q = bh(p)
    qby = by_from_bh(q)
    true_lost, true_gained = (muR > 0) & (muS < 0), (muR < 0) & (muS > 0)
    correct = np.where(lost, true_lost, true_gained)
    n_true = int(true_lost.sum() + true_gained.sum())
    out = {"n_true_reversals": n_true}
    for name, qq in (("BH", q), ("BY", qby)):
        for lev in LEVELS:
            d = qq < lev
            nd, nc = int(d.sum()), int((d & correct).sum())
            out[f"{name}_{lev}"] = {"disc": nd, "false": nd - nc, "fdp": (nd - nc) / max(nd, 1),
                                    "power": nc / max(n_true, 1)}
    return out


def describe(zR, zS, cls) -> dict:
    """Scale descriptors of one simulated screen (first replicate), for comparison with the census."""
    sigR, sigS = np.abs(zR) > 2.0, np.abs(zS) > 2.0
    both = sigR & sigS
    return {"share_nonnull_rest": float(np.isin(cls, [1, 3, 4, 5]).mean()),
            "share_nonnull_48h": float(np.isin(cls, [2, 3, 4, 5]).mean()),
            "share_abs_z_gt2_rest": float(sigR.mean()), "share_abs_z_gt2_48h": float(sigS.mean()),
            "share_both_abs_z_gt2": float(both.mean()),
            "opposite_sign_share_of_both": float((both & (np.sign(zR) != np.sign(zS))).sum() / max(both.sum(), 1))}


def summarise(reps: list) -> dict:
    out = {"replicates": len(reps), "mean_true_reversals": float(np.mean([r["n_true_reversals"] for r in reps]))}
    for key in [k for k in reps[0] if k != "n_true_reversals"]:
        fdp = np.array([r[key]["fdp"] for r in reps])
        out[key] = {"mean_fdp": float(fdp.mean()),
                    "mcse_fdp": float(fdp.std(ddof=1) / np.sqrt(len(fdp))) if len(fdp) > 1 else 0.0,
                    "p90_fdp": float(np.quantile(fdp, 0.9)),
                    "mean_discoveries": float(np.mean([r[key]["disc"] for r in reps])),
                    "mean_false": float(np.mean([r[key]["false"] for r in reps])),
                    "mean_power": float(np.mean([r[key]["power"] for r in reps]))}
    return out


def validate(n_reg: int, n_tgt: int, rep_scale: float) -> dict:
    seeds = np.random.SeedSequence(SEED).spawn(len(SCEN) + 1)
    out = {"design": DESIGN, "n_regulators": n_reg, "n_targets": n_tgt, "levels": list(LEVELS),
           "criterion": "per gating scenario and BH level q: mean FDP <= q + 2 Monte Carlo SE; "
                        f"G1-G5 also mean BH q<0.10 discoveries >= {MIN_DISCOVERIES}",
           "scenarios": {}}
    all_pass = True
    for (name, (hetero, dep, nrep)), ss in zip(SCEN.items(), seeds):
        rng = np.random.default_rng(ss)
        nrep = max(2, int(round(nrep * rep_scale)))
        reps, desc = [], None
        t0 = time.time()
        for i in range(nrep):
            zR, zS, muR, muS, cls = simulate(rng, MIX[name], hetero, dep, n_reg, n_tgt)
            if i == 0:
                desc = describe(zR, zS, cls)
            reps.append(evaluate(zR, zS, muR, muS))
            del zR, zS, muR, muS, cls
        s = summarise(reps)
        checks = {f"BH_{lev}": s[f"BH_{lev}"]["mean_fdp"] <= lev + 2 * s[f"BH_{lev}"]["mcse_fdp"] for lev in LEVELS}
        if name != "G6_no_reversals":
            checks["non_vacuous"] = s["BH_0.1"]["mean_discoveries"] >= MIN_DISCOVERIES
        passed = all(checks.values())
        all_pass &= passed
        out["scenarios"][name] = {"mixture": MIX[name], "heterogeneous_regulators": hetero, "dependence": dep,
                                  "scale_first_replicate": desc, "summary": s, "checks": checks, "pass": passed}
        print(f"[validate] {name}: {nrep} reps in {time.time() - t0:.0f}s; "
              f"BH0.10 mean FDP {s['BH_0.1']['mean_fdp']:.4f} (SE {s['BH_0.1']['mcse_fdp']:.4f}), "
              f"disc {s['BH_0.1']['mean_discoveries']:.0f}; BH0.05 mean FDP {s['BH_0.05']['mean_fdp']:.4f}; "
              f"pass={passed}", flush=True)
    # stress, reported only: over-dispersed null analysed as is (T1) and after rescaling by the true factor (T2)
    rng = np.random.default_rng(seeds[-1])
    t1, t2 = [], []
    for _ in range(max(2, int(round(STRESS_REPS * rep_scale)))):
        zR, zS, muR, muS, _ = simulate(rng, MIX["G4_heterogeneous"], True, DEP_DEFAULT, n_reg, n_tgt, STRESS_SD)
        t1.append(evaluate(zR, zS, muR, muS))
        t2.append(evaluate(zR / STRESS_SD, zS / STRESS_SD, muR, muS))
    out["stress_not_gating"] = {"noise_sd": STRESS_SD,
                                "T1_overdispersed_null_as_is": summarise(t1),
                                "T2_rescaled_by_true_factor": summarise(t2)}
    for nm, s in (("T1", out["stress_not_gating"]["T1_overdispersed_null_as_is"]),
                  ("T2", out["stress_not_gating"]["T2_rescaled_by_true_factor"])):
        print(f"[stress] {nm}: BH0.10 mean FDP {s['BH_0.1']['mean_fdp']:.4f}, BH0.05 {s['BH_0.05']['mean_fdp']:.4f}",
              flush=True)
    out["pass"] = bool(all_pass)
    return out


# ---------------------------------------------------------------- real data


def cat(g: h5py.Group, k: str) -> np.ndarray:
    n = g[k]
    if isinstance(n, h5py.Group):
        c = n["categories"][:]
        vals = np.array([x.decode() if isinstance(x, bytes) else str(x) for x in c])
        return vals[n["codes"][:]]
    return np.array([x.decode() if isinstance(x, bytes) else str(x) for x in n[:]])


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def load_real() -> dict:
    """Rows and columns exactly as null_proportion_census.py / false_call_reversals.py select them."""
    cen = pd.read_csv(CENSUS)
    cen = cen[~cen["is_self"].astype(bool)]
    assert len(cen) == 83489 and (cen["kind"] == "rev").sum() == 4379
    regs = sorted(cen["regulator"].unique())
    tgt = set(cen["target_ensg"].unique())
    assert len(regs) == 617 and len(tgt) == 9554
    ensg_of = dict(zip(cen["regulator"], cen["regulator_ensg"]))
    Z, P, A, L = {}, {}, {}, {}
    with h5py.File(DE, "r") as f:
        var_ids = cat(f["var"], "gene_ids")
        obs_pert = cat(f["obs"], "target_contrast_gene_name")
        obs_cond = cat(f["obs"], "culture_condition")
        for s in STATES:
            rows = {}
            for r in np.flatnonzero((obs_cond == s) & np.isin(obs_pert, regs)):
                rows.setdefault(obs_pert[r], int(r))          # first deposited row per regulator, as before
            idx = np.array([rows[g] for g in regs])
            order = np.argsort(idx)
            inv = np.empty_like(order)
            inv[order] = np.arange(len(order))
            for D, layer in ((Z, "zscore"), (P, "p_value"), (A, "adj_p_value"), (L, "log_fc")):
                D[s] = f[f"layers/{layer}"][idx[order], :][inv]
    notself = np.ones(Z["Rest"].shape, bool)
    for i, g in enumerate(regs):
        notself[i, var_ids == ensg_of[g]] = False
    fin_pa = np.isfinite(P["Rest"]) & np.isfinite(P["Stim48hr"]) & np.isfinite(A["Rest"]) & np.isfinite(A["Stim48hr"])
    census_col = np.isin(var_ids, list(tgt))
    use = census_col[None, :] & notself & fin_pa                         # the census scripts' universe
    both = use & (A["Rest"] < CENSUS_ALPHA) & (A["Stim48hr"] < CENSUS_ALPHA)
    rev = both & (np.sign(L["Rest"]) != np.sign(L["Stim48hr"]))
    ii, jj = np.nonzero(both)
    assert set(zip(np.array(regs)[ii], var_ids[jj])) == set(zip(cen["regulator"], cen["target_ensg"])), "census guard"
    assert int(both.sum()) == 83489 and int(rev.sum()) == 4379, "census guard"
    ri, rj = np.nonzero(rev)
    cr = cen[cen["kind"] == "rev"]
    assert set(zip(np.array(regs)[ri], var_ids[rj])) == set(zip(cr["regulator"], cr["target_ensg"])), "reversal guard"
    print(f"[guard] {int(both.sum())} edges, {int(rev.sum())} reversals reproduced", flush=True)
    # the z layer must be finite wherever the census universe is defined, and must be the Wald statistic
    n_z_nonfinite = int((use & ~(np.isfinite(Z["Rest"]) & np.isfinite(Z["Stim48hr"]))).sum())
    assert n_z_nonfinite == 0, f"{n_z_nonfinite} non-finite z in the census universe"
    fin_full = fin_pa & np.isfinite(Z["Rest"]) & np.isfinite(Z["Stim48hr"])
    wald = {}
    for s in STATES:
        m = notself & fin_full
        sign_mismatch = int((np.sign(Z[s][m]) != np.sign(L[s][m])).sum())
        pz = 2 * norm.sf(np.abs(Z[s][m]))
        ok = P[s][m] > 1e-250
        rel = np.abs(pz[ok] - P[s][m][ok]) / P[s][m][ok]
        wald[s] = {"tests": int(m.sum()), "sign_z_vs_log_fc_mismatches": sign_mismatch,
                   "p_from_z_max_rel_diff": float(rel.max()), "p_from_z_median_rel_diff": float(np.median(rel))}
        assert sign_mismatch == 0 and rel.max() < 1e-6, f"Wald identity fails in {s}: {wald[s]}"
    return {"cen": cen, "regs": np.array(regs), "var_ids": var_ids, "Z": Z, "A": A, "L": L,
            "use": use, "use_full": notself & fin_full, "both": both, "rev": rev, "wald": wald,
            "targets_single_edge": int((cen["target_ensg"].value_counts() == 1).sum())}


def run_universe(Z: dict, mask: np.ndarray, c: float = 1.0) -> dict:
    """The planned procedure over every pair of a universe; returns matrices aligned to the full grid."""
    p, pl, pg, lost = conjunction(Z["Rest"][mask] / c, Z["Stim48hr"][mask] / c)
    q = bh(p)
    qby = by_from_bh(q)
    out = {}
    for nm, v in (("p", p), ("p_lost", pl), ("p_gained", pg), ("q_BH", q), ("q_BY", qby)):
        M = np.full(mask.shape, np.nan)
        M[mask] = v
        out[nm] = M
    LM = np.zeros(mask.shape, bool)
    LM[mask] = lost
    out["lost"] = LM
    out["n_tests"] = int(mask.sum())
    return out


def counts(res: dict, R: dict, method: str, lev: float) -> dict:
    d = res[method] < lev                      # NaN outside the universe compares False
    in_rev = d & R["rev"]
    outside = d & ~R["both"]
    stable_hit = int((d & R["both"] & ~R["rev"]).sum())
    assert stable_hit == 0, "a conjunction discovery cannot be a stable census edge"
    return {"discoveries": int(d.sum()), "lost_on_activation": int((d & res["lost"]).sum()),
            "gained_on_activation": int((d & ~res["lost"]).sum()),
            "census_reversals_discovered": int(in_rev.sum()),
            "share_of_4379": float(in_rev.sum() / 4379), "outside_census": int(outside.sum())}


def real_data(R: dict) -> tuple:
    regs, var_ids, A, L, Z, cen = R["regs"], R["var_ids"], R["A"], R["L"], R["Z"], R["cen"]
    prim = run_universe(Z, R["use"])
    full = run_universe(Z, R["use_full"])
    sens_c = {c: run_universe(Z, R["use"], c) for c in C_SENS}
    res = {"universe_primary": {"tests": prim["n_tests"], "regulators": int(len(regs)), "target_columns": 9554,
                                "targets_entering_via_single_census_edge": R["targets_single_edge"]},
           "universe_full_rows": {"tests": full["n_tests"], "gene_columns": int(len(var_ids))},
           "wald_identity_check": R["wald"]}
    res["primary_BH"] = {f"q<{lev}": counts(prim, R, "q_BH", lev) for lev in LEVELS}
    res["sensitivity_BY"] = {f"q<{lev}": counts(prim, R, "q_BY", lev) for lev in LEVELS}
    res["sensitivity_full_rows_BH"] = {f"q<{lev}": counts(full, R, "q_BH", lev) for lev in LEVELS}
    res["sensitivity_full_rows_BY"] = {f"q<{lev}": counts(full, R, "q_BY", lev) for lev in LEVELS}
    res["sensitivity_overdispersion_BH"] = {f"c={c}": {f"q<{lev}": counts(sens_c[c], R, "q_BH", lev) for lev in LEVELS}
                                            for c in C_SENS}
    # discoveries outside the census, primary universe, q < 0.10: why they are outside
    d = prim["q_BH"] < LEVELS[0]
    oi, oj = np.nonzero(d & ~R["both"])
    sym = dict(zip(cen["target_ensg"], cen["target"]))
    outside = pd.DataFrame({
        "regulator": regs[oi], "target": [sym.get(e, "") for e in var_ids[oj]], "target_ensg": var_ids[oj],
        "z_Rest": Z["Rest"][oi, oj], "z_Stim48hr": Z["Stim48hr"][oi, oj],
        "lfc_Rest": L["Rest"][oi, oj], "lfc_Stim48hr": L["Stim48hr"][oi, oj],
        "adjp_Rest": A["Rest"][oi, oj], "adjp_Stim48hr": A["Stim48hr"][oi, oj],
        "p_conj": prim["p"][oi, oj], "q_BH": prim["q_BH"][oi, oj],
        "orientation": np.where(prim["lost"][oi, oj], "lost_on_activation", "gained_on_activation")})
    fr, fs = outside["adjp_Rest"] >= CENSUS_ALPHA, outside["adjp_Stim48hr"] >= CENSUS_ALPHA
    outside["reason"] = np.select([fr & fs, fr, fs], ["per-regulator BH >= 0.10 in both states",
                                                      "per-regulator BH >= 0.10 at Rest",
                                                      "per-regulator BH >= 0.10 at 48 h"], "unexplained")
    assert (outside["reason"] != "unexplained").all()
    res["outside_census_primary_q<0.1"] = {"n": int(len(outside)),
                                           "by_reason": outside["reason"].value_counts().to_dict(),
                                           "regulators": int(outside["regulator"].nunique()),
                                           "max_adjp_failing_state": float(np.nanmax(np.where(
                                               fr, outside["adjp_Rest"], outside["adjp_Stim48hr"])))
                                           if len(outside) else None}
    # per-edge table for the 4,379 census reversals
    ri, rj = np.nonzero(R["rev"])
    E = pd.DataFrame({"regulator": regs[ri], "target_ensg": var_ids[rj],
                      "z_Rest": Z["Rest"][ri, rj], "z_Stim48hr": Z["Stim48hr"][ri, rj],
                      "p_lost": prim["p_lost"][ri, rj], "p_gained": prim["p_gained"][ri, rj],
                      "p_conj": prim["p"][ri, rj], "q_BH": prim["q_BH"][ri, rj], "q_BY": prim["q_BY"][ri, rj],
                      "q_BH_full_rows": full["q_BH"][ri, rj],
                      "q_BH_c1.1": sens_c[1.1]["q_BH"][ri, rj], "q_BH_c1.2": sens_c[1.2]["q_BH"][ri, rj],
                      "conj_orientation": np.where(prim["lost"][ri, rj], "lost_on_activation", "gained_on_activation")})
    cr = cen[cen["kind"] == "rev"][["regulator", "regulator_ensg", "target", "target_ensg", "direction",
                                    "lfc_Rest", "lfc_Stim48", "adjp_Rest", "adjp_Stim48"]]
    E = cr.merge(E, on=["regulator", "target_ensg"], how="left", validate="one_to_one")
    assert len(E) == 4379 and E["p_conj"].notna().all()
    assert (E["direction"] == E["conj_orientation"]).all(), "census orientation and z orientation disagree"
    E["weaker_abs_lfc"] = np.minimum(E["lfc_Rest"].abs(), E["lfc_Stim48"].abs())
    E["in_532"], E["in_100"] = E["weaker_abs_lfc"] > 0.5, E["weaker_abs_lfc"] > 1.0
    assert int(E["in_532"].sum()) == 532 and int(E["in_100"].sum()) == 100
    for lev in LEVELS:
        E[f"disc_BH_q<{lev}"] = E["q_BH"] < lev
        E[f"disc_BY_q<{lev}"] = E["q_BY"] < lev
    E = E.drop(columns="conj_orientation")
    res["subsets"] = {}
    for nm, sub in (("all_4379", E), ("weaker_endpoint_gt_0.5_(532)", E[E["in_532"]]),
                    ("weaker_endpoint_gt_1.0_(100)", E[E["in_100"]])):
        res["subsets"][nm] = {"n": int(len(sub)), **{f"{m}_q<{lev}": int(sub[f"disc_{m}_q<{lev}"].sum())
                                                      for m in ("BH", "BY") for lev in LEVELS}}
    # by regulator
    dmat = prim["q_BH"] < LEVELS[0]
    d05 = prim["q_BH"] < LEVELS[1]
    per = pd.DataFrame({"regulator": regs, "census_reversals": R["rev"].sum(1),
                        "disc_q<0.1": dmat.sum(1), "disc_q<0.05": d05.sum(1),
                        "census_reversals_disc_q<0.1": (dmat & R["rev"]).sum(1),
                        "census_reversals_disc_q<0.05": (d05 & R["rev"]).sum(1),
                        "outside_census_q<0.1": (dmat & ~R["both"]).sum(1)})
    res["named_regulators"] = per[per["regulator"].isin(TOP_REGS)].set_index("regulator").loc[list(TOP_REGS)] \
        .reset_index().to_dict("records")
    res["top10_regulators_by_discoveries_q<0.1"] = per.sort_values(["disc_q<0.1", "regulator"],
                                                                   ascending=[False, True]).head(10).to_dict("records")
    res["regulators_with_any_discovery_q<0.1"] = int((per["disc_q<0.1"] > 0).sum())
    res["min_q_BH_among_4379"] = float(E["q_BH"].min())
    return res, E, outside


def to_builtin(o):
    if isinstance(o, dict):
        return {str(k): to_builtin(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [to_builtin(v) for v in o]
    if isinstance(o, np.generic):
        return o.item()
    return o


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--smoke", action="store_true", help="tiny simulation-only check; no real data, no outputs")
    args = ap.parse_args()
    if args.smoke:
        val = validate(n_reg=60, n_tgt=400, rep_scale=0.1)
        print(json.dumps({"smoke_pass": val["pass"]}))
        return

    t0 = time.time()
    val = validate(N_REG, N_TGT, 1.0)
    meta = {"_what": "A1f: conjunction (intersection-union) test for opposite true signs, BH over all pairs",
            "design": DESIGN, "seed": SEED, "script_sha256": sha256(Path(__file__)),
            "versions": {"numpy": np.__version__, "scipy": scipy.__version__, "pandas": pd.__version__,
                         "h5py": h5py.__version__},
            "assumption": ASSUMPTION, "validation": val}
    if not val["pass"]:
        meta["status"] = "VALIDATION_FAILED_NO_REAL_DATA_READ"
        OUT_JSON.write_text(json.dumps(to_builtin(meta), indent=1))
        sys.exit("A1f failed its known-truth validation; stopping before real data (see JSON)")
    print(f"[validate] all gating scenarios pass ({time.time() - t0:.0f}s); reading real data", flush=True)

    R = load_real()
    res, E, outside = real_data(R)
    meta["status"] = "VALIDATION_PASSED_REAL_DATA_RUN"
    meta["inputs"] = {"de_stats": str(DE.relative_to(ROOT.parent)), "de_stats_bytes": DE.stat().st_size,
                      "de_stats_mtime": DE.stat().st_mtime, "census": str(CENSUS.relative_to(ROOT)),
                      "census_sha256": sha256(CENSUS)}
    meta["results"] = res
    meta["outputs"] = {"edges": str(OUT_EDGES.relative_to(ROOT)), "outside_census": str(OUT_OUTSIDE.relative_to(ROOT))}
    E.to_csv(OUT_EDGES, index=False)
    outside.to_csv(OUT_OUTSIDE, index=False)
    OUT_JSON.write_text(json.dumps(to_builtin(meta), indent=1))
    print(json.dumps(to_builtin({k: v for k, v in res.items()
                                 if k not in ("top10_regulators_by_discoveries_q<0.1",)}), indent=1))
    print(f"[done] {time.time() - t0:.0f}s", flush=True)


if __name__ == "__main__":
    main()
