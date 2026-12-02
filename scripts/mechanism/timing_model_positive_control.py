#!/usr/bin/env python3
"""Step 0b of the mechanism plan (NOTES.md, 23 October 2026): positive and negative controls
for the timing-shift model, run before any census outcome is linked to it.

Question: if knockdown effects carried a timing component (displacement x target slope), would
the planned estimator recover it from atlas-like data, and would it stay silent when there is
none? No census label is read. Each background is a real atlas knockdown profile whose genes are
permuted, so its only link to the slopes is the component added here.

Simulated regulator r, state s in {Rest, Stim48hr}:
  beta_rs = background_rs + tau_rs * x_s
  background  a real knockdown's z-scores, genes permuted within Rest-SE deciles (one permutation
              for both states, which keeps each background gene's real Rest-48 h coupling),
              rescaled by each gene's own SE in that row
  x_s         GSE140244 slope from donor half A (generation); estimation uses half B, so slope
              measurement error is included
Scenarios: NULL (tau = 0), H1a (same sign in both states), H1b (opposite signs). Size q: tau_s
is set so that the 95th percentile over genes of |tau_s x_s| / SE equals q.

Pipeline under test, as planned for step 2:
  census edge  BH-adjusted p < 0.1 in both states (the census rule)
  tau_hat_s    Huber robust regression (primary; OLS secondary) of z on [1/SE, x/SE], fitted on
               genes that are not census edges of r
  prediction   sign(tau_hat_s * x_s) for each edge and state
  P1           odds ratio of reversal against slope sign change (sign x_Rest != sign x_48)
  P2           share of reversal edges whose Rest sign matches the predicted Rest sign
Negative control: the same pipeline with estimation slopes permuted across genes.

Estimator history (outcome-blind; no census label read by either version):
  v1  z on [1/SE, x/SE]. FAILED C1: under NULL with true slopes 10.0% of tau tests had p < 0.05
      (5.3% with permuted slopes). Background effects whose mean varies with expression leak into
      tau through slopes that also vary with expression. Kept as *_v1.json / *_v1_metrics.tsv.
  v2  adds a separate intercept for each decile of the row's own log baseMean. FAILED C1
      again (NULL true-slope FPR 0.090). The larger problem shows in the permuted-slope rows:
      model-based p-values were anti-conservative throughout (mean FPR 0.074 Huber, 0.073 OLS),
      because real knockdown backgrounds are heavy-tailed and structured. Kept as *_v2 files.
  v3  weighted least squares (weights 1/SE^2) with one intercept per joint stratum of Rest and
      Stim48hr expression (quintile x quintile of log baseMean), and a permutation p-value from
      shuffling slopes within strata (500 draws). The tau point estimate is unchanged in kind;
      only its inference is replaced. Huber is dropped: v1 and v2 showed no difference from OLS.
      Criteria unchanged.

Pass criteria, fixed before running:
  C1 calibration    NULL, primary estimator: share of tau tests with p < 0.05 is <= 0.075
  C2 negative ctrl  H1a, q = 3: P1 odds ratio within [0.8, 1.25] and P2 within [0.45, 0.55]
  C3 positive ctrl  H1a, q = 3: sign recovery >= 0.95 in both states, P1 OR >= 2, P2 >= 0.80
Power over q, and H1b, are reported but not gated.

Writes data/mechanism/timing_model_positive_control.json and _metrics.tsv
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from scipy.stats import norm

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT / "scripts"), str(ROOT / "scripts/analysis")]
from arce_protein_rna_concordance import ZHU, categorical  # noqa: E402

FEATURES = ROOT / "data/mechanism/gse140244_trajectory_features.tsv"
OUT = ROOT / "data/mechanism/timing_model_positive_control.json"
METRICS = ROOT / "data/mechanism/timing_model_positive_control_metrics.tsv"
ESTIMATOR_VERSION = "v3_wls_joint_expression_strata_permutation_p"
N_PERM = 500
SEED, K_BACKGROUND = 20261023, 150
Q_GRID = (0.5, 1.0, 2.0, 3.0, 5.0)
STATES = ("Rest", "Stim48hr")
SLOPE = {"Rest": "slope_rest", "Stim48hr": "slope_48"}
CENSUS_FDR = 0.1
CRITERIA = {"C1_null_fpr_max": 0.075, "C2_or_range": (0.8, 1.25), "C2_p2_range": (0.45, 0.55),
            "C3_sign_recovery_min": 0.95, "C3_or_min": 2.0, "C3_p2_min": 0.80, "gate_q": 3.0}


def bh(p: np.ndarray) -> np.ndarray:
    n = len(p)
    order = np.argsort(p)
    ranked = p[order] * n / np.arange(1, n + 1)
    adj = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty(n)
    out[order] = np.minimum(adj, 1.0)
    return out


def odds_ratio(a: np.ndarray, b: np.ndarray) -> float:
    """Haldane-corrected odds ratio of two boolean vectors."""
    n11 = np.sum(a & b) + 0.5; n10 = np.sum(a & ~b) + 0.5
    n01 = np.sum(~a & b) + 0.5; n00 = np.sum(~a & ~b) + 0.5
    return float(n11 * n00 / (n10 * n01))


def joint_strata(bm_rest: np.ndarray, bm_48: np.ndarray) -> np.ndarray:
    """Quintile of Rest expression x quintile of Stim48hr expression, 25 strata."""
    qr = pd.qcut(np.log1p(bm_rest), 5, labels=False, duplicates="drop").astype(int)
    q4 = pd.qcut(np.log1p(bm_48), 5, labels=False, duplicates="drop").astype(int)
    return qr * 5 + q4


def fit_tau(beta: np.ndarray, se: np.ndarray, x: np.ndarray, strata: np.ndarray,
            rng: np.random.Generator) -> tuple[float, float]:
    """WLS of beta on x with one intercept per stratum; p from shuffling x within strata."""
    w = 1 / se ** 2
    groups = [np.flatnonzero(strata == k) for k in np.unique(strata)]

    def centre(v: np.ndarray) -> np.ndarray:
        out = np.empty_like(v)
        for idx in groups:
            wk = w[idx]
            out[..., idx] = v[..., idx] - (v[..., idx] * wk).sum(-1, keepdims=True) / wk.sum()
        return out

    rb, rx = centre(beta), centre(x)
    tau = float((w * rx * rb).sum() / (w * rx * rx).sum())
    xp = np.empty((N_PERM, len(x)))
    for idx in groups:
        xp[:, idx] = rng.permuted(np.tile(x[idx], (N_PERM, 1)), axis=1)
    rxp = centre(xp)
    null = (w * rxp * rb).sum(1) / (w * rxp * rxp).sum(1)
    return tau, float((1 + np.sum(np.abs(null) >= abs(tau))) / (N_PERM + 1))


def load_backgrounds(genes: pd.Index, rng: np.random.Generator):
    with h5py.File(ZHU, "r") as f:
        var = categorical(f["var"], "gene_ids")
        cond = categorical(f["obs"], "culture_condition")
        pert = categorical(f["obs"], "target_contrast")
        ok = np.asarray(f["obs/ontarget_significant"][:]).astype(bool)
        rows = {}
        for i, (p, c) in enumerate(zip(pert, cond)):
            if c in STATES and ok[i]:
                rows.setdefault(p, {})[c] = i
        both = sorted(p for p, d in rows.items() if len(d) == 2)
        chosen = sorted(rng.choice(both, K_BACKGROUND, replace=False))
        col = pd.Series(np.arange(len(var)), index=var)
        cols = col.reindex(genes).to_numpy()
        keep = ~np.isnan(cols)
        cols = cols[keep].astype(int)
        order = np.argsort(cols)
        out = {}
        for s in STATES:
            idx = np.array([rows[p][s] for p in chosen])
            srt = np.argsort(idx)
            lfc = f["layers/log_fc"][np.sort(idx), :][np.argsort(srt)][:, cols[order]]
            se = f["layers/lfcSE"][np.sort(idx), :][np.argsort(srt)][:, cols[order]]
            bm = f["layers/baseMean"][np.sort(idx), :][np.argsort(srt)][:, cols[order]]
            out[s] = (lfc, se, bm)
    return chosen, np.asarray(genes)[keep][order], len(both), out


def main() -> None:
    t0 = time.time()
    rng = np.random.default_rng(SEED)
    rng_perm = np.random.default_rng(SEED + 1)     # separate stream: scenarios match v1 and v2
    feats = pd.read_csv(FEATURES, sep="\t").set_index("ensg")
    chosen, genes, n_eligible, bg = load_backgrounds(feats.index, rng)
    feats = feats.loc[genes]
    xa = {s: feats[f"{SLOPE[s]}_halfA"].to_numpy() for s in STATES}
    xb = {s: feats[f"{SLOPE[s]}_halfB"].to_numpy() for s in STATES}
    print(f"[0b] {len(genes):,} genes shared with the atlas; {K_BACKGROUND} backgrounds from "
          f"{n_eligible:,} eligible knockdowns")

    scenarios = [("NULL", 0.0)] + [(h, q) for h in ("H1a", "H1b") for q in Q_GRID]
    records, edges = [], []
    for k in range(K_BACKGROUND):
        lfc = {s: bg[s][0][k] for s in STATES}
        se = {s: bg[s][1][k] for s in STATES}
        bm = {s: bg[s][2][k] for s in STATES}
        ok = np.all([np.isfinite(lfc[s]) & np.isfinite(se[s]) & (se[s] > 0) & np.isfinite(bm[s])
                     for s in STATES], axis=0)
        z_real = {s: lfc[s][ok] / se[s][ok] for s in STATES}
        se_k = {s: se[s][ok] for s in STATES}
        xa_k = {s: xa[s][ok] for s in STATES}
        xb_k = {s: xb[s][ok] for s in STATES}
        strata_k = joint_strata(bm["Rest"][ok], bm["Stim48hr"][ok])
        # one within-decile permutation for both states
        dec = pd.qcut(se_k["Rest"], 10, labels=False, duplicates="drop")
        perm = np.arange(ok.sum())
        for d in np.unique(dec):
            ii = np.flatnonzero(dec == d)
            perm[ii] = rng.permutation(ii)
        xperm = rng.permutation(ok.sum())
        for scen, q in scenarios:
            sign0 = rng.choice([-1.0, 1.0])
            signs = {"Rest": sign0, "Stim48hr": sign0 if scen != "H1b" else -sign0}
            beta, z, adj = {}, {}, {}
            for s in STATES:
                scale = np.quantile(np.abs(xa_k[s]) / se_k[s], 0.95)
                tau = 0.0 if scen == "NULL" else signs[s] * q / scale
                beta[s] = z_real[s][perm] * se_k[s] + tau * xa_k[s]
                z[s] = beta[s] / se_k[s]
                adj[s] = bh(2 * norm.sf(np.abs(z[s])))
            census = (adj["Rest"] < CENSUS_FDR) & (adj["Stim48hr"] < CENSUS_FDR)
            rev = census & (np.sign(beta["Rest"]) != np.sign(beta["Stim48hr"]))
            fit_set = ~census
            for control in ("true_slopes", "permuted_slopes"):
                x_est = {s: (xb_k[s] if control == "true_slopes" else xb_k[s][xperm]) for s in STATES}
                for est in ("wls_perm",):
                    tau_hat, pval = {}, {}
                    for s in STATES:
                        tau_hat[s], pval[s] = fit_tau(beta[s][fit_set], se_k[s][fit_set],
                                                      x_est[s][fit_set], strata_k[fit_set],
                                                      rng_perm)
                    records.append({"bg": k, "scenario": scen, "q": q, "control": control,
                                    "estimator": est, "true_sign_rest": signs["Rest"] if scen != "NULL" else 0.0,
                                    "true_sign_48": signs["Stim48hr"] if scen != "NULL" else 0.0,
                                    "tau_hat_rest": tau_hat["Rest"], "tau_hat_48": tau_hat["Stim48hr"],
                                    "p_rest": pval["Rest"], "p_48": pval["Stim48hr"],
                                    "n_census": int(census.sum()), "n_rev": int(rev.sum())})
                    ii = np.flatnonzero(census)
                    edges.append(pd.DataFrame({
                        "bg": k, "scenario": scen, "q": q, "control": control, "estimator": est,
                        "rev": rev[ii],
                        "slope_change": np.sign(x_est["Rest"][ii]) != np.sign(x_est["Stim48hr"][ii]),
                        "rest_sign_obs": np.sign(beta["Rest"][ii]),
                        "rest_sign_pred": np.sign(tau_hat["Rest"] * x_est["Rest"][ii])}))
        if (k + 1) % 25 == 0:
            print(f"     {k + 1}/{K_BACKGROUND} backgrounds, {time.time() - t0:.0f}s")

    rec = pd.DataFrame(records)
    edg = pd.concat(edges, ignore_index=True)
    rows = []
    for (scen, q, control, est), r in rec.groupby(["scenario", "q", "control", "estimator"]):
        e = edg[(edg.scenario == scen) & (edg.q == q) & (edg.control == control) & (edg.estimator == est)]
        er = e[e.rev]
        row = {"scenario": scen, "q": q, "control": control, "estimator": est,
               "n_regulators": len(r), "census_edges": len(e), "reversals": int(e.rev.sum()),
               "p_lt_05_share": float(np.mean(np.r_[r.p_rest, r.p_48] < 0.05)),
               "P1_odds_ratio": odds_ratio(e.rev.to_numpy(), e.slope_change.to_numpy()),
               "P2_rest_sign_match": float(np.mean(er.rest_sign_obs == er.rest_sign_pred)) if len(er) else np.nan}
        if scen != "NULL":
            row["sign_recovery_rest"] = float(np.mean(np.sign(r.tau_hat_rest) == r.true_sign_rest))
            row["sign_recovery_48"] = float(np.mean(np.sign(r.tau_hat_48) == r.true_sign_48))
        rows.append(row)
    metrics = pd.DataFrame(rows)
    metrics.to_csv(METRICS, sep="\t", index=False)

    def get(scen, q, control, est="wls_perm"):
        m = metrics[(metrics.scenario == scen) & (metrics.q == q) & (metrics.control == control)
                    & (metrics.estimator == est)]
        assert len(m) == 1, (scen, q, control, est)
        return m.iloc[0]

    gq = CRITERIA["gate_q"]
    null_true = get("NULL", 0.0, "true_slopes")
    neg = get("H1a", gq, "permuted_slopes")
    pos = get("H1a", gq, "true_slopes")
    verdict = {
        "C1_calibration": bool(null_true.p_lt_05_share <= CRITERIA["C1_null_fpr_max"]),
        "C2_negative_control": bool(CRITERIA["C2_or_range"][0] <= neg.P1_odds_ratio <= CRITERIA["C2_or_range"][1]
                                    and CRITERIA["C2_p2_range"][0] <= neg.P2_rest_sign_match <= CRITERIA["C2_p2_range"][1]),
        "C3_positive_control": bool(min(pos.sign_recovery_rest, pos.sign_recovery_48) >= CRITERIA["C3_sign_recovery_min"]
                                    and pos.P1_odds_ratio >= CRITERIA["C3_or_min"]
                                    and pos.P2_rest_sign_match >= CRITERIA["C3_p2_min"]),
    }
    verdict["PASS"] = all(verdict.values())
    out = {"_what": "mechanism plan step 0b: timing-model positive and negative controls; no census outcome read",
           "estimator_version": ESTIMATOR_VERSION,
           "v1_result": "FAILED C1 (NULL true-slope FPR 0.100 > 0.075); see timing_model_positive_control_v1.json",
           "v2_result": "FAILED C1 (NULL true-slope FPR 0.090); model p anti-conservative throughout; see _v2.json",
           "n_perm": N_PERM,
           "seed": SEED, "k_backgrounds": K_BACKGROUND, "eligible_backgrounds": n_eligible,
           "genes": int(len(genes)), "q_grid": Q_GRID, "census_fdr": CENSUS_FDR,
           "criteria": CRITERIA, "verdict": verdict,
           "gate_rows": {"C1_null": null_true.to_dict(), "C2_negative": neg.to_dict(), "C3_positive": pos.to_dict()},
           "features_sha256_source": "data/mechanism/gse140244_trajectory_features_manifest.json",
           "runtime_s": round(time.time() - t0)}
    OUT.write_text(json.dumps(out, indent=1, default=float))
    show = metrics.round(3)
    print(show.to_string(index=False))
    print("verdict:", verdict)


if __name__ == "__main__":
    main()
