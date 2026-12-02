#!/usr/bin/env python3
"""A1b: how much of the census could be false discovery? (CSBJ revision, Reviewer 2 concern 1)

Correction, 25 November 2026 (outputs unchanged): `fdp_*` = pi0 * 0.10 is the expected
per-state FDR of the BH discovery set at q < 0.10, not a measured false-discovery proportion, and
it does not estimate the false-reversal proportion after both-state or magnitude selection. The
universe is the census's own regulators x targets with finite statistics, not the whole screen.
The JSON's "_what" string predates this correction.

Reviewer 2 argues that if the false-discovery proportion were 5% per state, about 9.75% of
both-significant edges would contain at least one null call, half of those would show opposite
signs by chance, and the resulting ~4.9% would account for the observed 5.2%.

The arithmetic is sound given its inputs. Its inputs are assumed, not measured: a 5% false-discovery
proportion, and independence between the two states' discovery sets. Both can be checked against the
atlas itself, which is what this script does.

Step 1. Estimate the proportion of true nulls, pi0, separately in each state, by Storey's method on
the p-value distribution of the full tested universe (census-eligible regulators, trans edges only).
Storey's estimator is the standard one: for a tuning parameter lambda, pi0(lambda) = #{p > lambda} /
(m (1 - lambda)); we report a lambda grid and the smoothed value, because a single lambda is a
choice and the reviewer is entitled to see the sensitivity.

Step 2. Translate pi0 into an expected count of false discoveries among the edges that passed the
census gate in each state: E[false] = pi0 * m * alpha_effective, where alpha_effective is the
realised per-state significance boundary.

Step 3. Propagate to the both-significant set under the reviewer's own independence assumption,
which is conservative here: conditioning on significance in both states enriches for true effects,
so treating the two calls as independent overstates contamination.

Step 4. A null call carries a sign unrelated to the other state, so half of the contaminated edges
are expected to show opposite signs. Compare that expectation with the 4,379 observed reversals.

Step 5. Repeat for the high-magnitude subset, where boundary noise cannot reach.

Writes data/revision/null_proportion_census.json
"""
from __future__ import annotations

import json
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
DE = ROOT.parent / "data/GWCD4i.DE_stats.h5ad"
CENSUS = ROOT / "data/census/census_master_edges.csv.gz"
OUT = ROOT / "data/revision/null_proportion_census.json"
STATES = ("Rest", "Stim48hr")
LAMBDAS = np.arange(0.05, 0.96, 0.05)


def cat(g: h5py.Group, k: str) -> np.ndarray:
    n = g[k]
    if isinstance(n, h5py.Group):
        c = n["categories"][:]
        vals = np.array([x.decode() if isinstance(x, bytes) else str(x) for x in c])
        return vals[n["codes"][:]]
    return np.array([x.decode() if isinstance(x, bytes) else str(x) for x in n[:]])


def storey_pi0(p: np.ndarray) -> dict:
    """Proportion of true nulls, over a lambda grid plus the conventional lambda = 0.5."""
    m = len(p)
    grid = {float(round(l, 2)): float(min(1.0, (p > l).sum() / (m * (1 - l)))) for l in LAMBDAS}
    # smoothed estimate: average the upper half of the grid, where the estimator stabilises
    upper = [v for k, v in grid.items() if k >= 0.5]
    return {"m": int(m), "grid": grid, "pi0_lambda_0.5": grid[0.5],
            "pi0_smoothed_upper_half": float(np.mean(upper)),
            "pi0_conservative_max": float(max(grid.values()))}


def main() -> None:
    OUT.parent.mkdir(parents=True, exist_ok=True)
    cen = pd.read_csv(CENSUS)
    cen = cen[~cen["is_self"].astype(bool)]
    assert len(cen) == 83489 and (cen["kind"] == "rev").sum() == 4379

    regs = set(cen["regulator"].unique())
    tgt_ensg = set(cen["target_ensg"].unique())

    with h5py.File(DE, "r") as f:
        var_ids = cat(f["var"], "gene_ids")
        obs_pert = cat(f["obs"], "target_contrast_gene_name")
        obs_cond = cat(f["obs"], "culture_condition")
        obs_ctr = cat(f["obs"], "target_contrast")
        col = np.array([i for i, g in enumerate(var_ids) if g in tgt_ensg])
        col_ensg = var_ids[col]
        assert len(col) == len(tgt_ensg), (len(col), len(tgt_ensg))

        per_state, keep_rows = {}, {}
        for st in STATES:
            rows = np.flatnonzero((obs_cond == st) & np.isin(obs_pert, list(regs)))
            # one row per regulator; if a regulator has several contrasts keep the first
            seen, chosen, names = set(), [], []
            for r in rows:
                if obs_pert[r] not in seen:
                    seen.add(obs_pert[r]); chosen.append(int(r)); names.append(obs_pert[r])
            chosen = np.array(chosen)
            order = np.argsort(chosen)
            keep_rows[st] = (chosen[order], np.array(names)[order])
            P = f["layers/p_value"][chosen[order], :][:, col]
            L = f["layers/log_fc"][chosen[order], :][:, col]
            A = f["layers/adj_p_value"][chosen[order], :][:, col]
            # drop each regulator's own gene: a self edge is not a trans test
            self_mask = np.zeros(P.shape, bool)
            ensg_of = dict(zip(cen["regulator"], cen["regulator_ensg"]))
            for i, nm in enumerate(keep_rows[st][1]):
                e = ensg_of.get(nm)
                if e is not None:
                    j = np.flatnonzero(col_ensg == e)
                    if len(j):
                        self_mask[i, j[0]] = True
            per_state[st] = {"p": P, "lfc": L, "adjp": A, "self": self_mask}
            print(f"[{st}] {len(chosen)} regulators x {len(col)} targets", flush=True)

    # align the two states on the same regulator order
    nm_r, nm_s = keep_rows["Rest"][1], keep_rows["Stim48hr"][1]
    common = np.array(sorted(set(nm_r) & set(nm_s)))
    ir = np.array([int(np.flatnonzero(nm_r == n)[0]) for n in common])
    is_ = np.array([int(np.flatnonzero(nm_s == n)[0]) for n in common])
    print(f"[align] {len(common)} regulators in both states", flush=True)

    ok = ~per_state["Rest"]["self"][ir] & ~per_state["Stim48hr"]["self"][is_]
    pr = per_state["Rest"]["p"][ir][ok]
    ps = per_state["Stim48hr"]["p"][is_][ok]
    ar = per_state["Rest"]["adjp"][ir][ok]
    as_ = per_state["Stim48hr"]["adjp"][is_][ok]
    lr = per_state["Rest"]["lfc"][ir][ok]
    ls = per_state["Stim48hr"]["lfc"][is_][ok]
    fin = np.isfinite(pr) & np.isfinite(ps) & np.isfinite(ar) & np.isfinite(as_)
    pr, ps, ar, as_, lr, ls = pr[fin], ps[fin], ar[fin], as_[fin], lr[fin], ls[fin]
    m = len(pr)

    pi0 = {st: storey_pi0(p) for st, p in (("Rest", pr), ("Stim48hr", ps))}
    both = (ar < 0.10) & (as_ < 0.10)
    rev = both & (np.sign(lr) != np.sign(ls))
    n_both, n_rev = int(both.sum()), int(rev.sum())

    out = {
        "_what": "measured null proportion and the reversal count it can explain",
        "universe": {"regulators": int(len(common)), "targets": int(len(col)),
                     "trans_tests_per_state": m},
        "census_crosscheck": {"both_significant_here": n_both, "reversing_here": n_rev,
                              "reversal_rate_here": float(n_rev / n_both),
                              "published_both_significant": 83489, "published_reversing": 4379,
                              "published_rate": 4379 / 83489},
        "pi0": pi0,
    }

    # expected false discoveries among the per-state significant sets, and the reversals they imply
    exp = {}
    for label, p0r, p0s in (("smoothed", pi0["Rest"]["pi0_smoothed_upper_half"],
                             pi0["Stim48hr"]["pi0_smoothed_upper_half"]),
                            ("lambda_0.5", pi0["Rest"]["pi0_lambda_0.5"],
                             pi0["Stim48hr"]["pi0_lambda_0.5"]),
                            ("conservative", pi0["Rest"]["pi0_conservative_max"],
                             pi0["Stim48hr"]["pi0_conservative_max"])):
        # realised false-discovery proportion in each state's significant set, Storey-adjusted BH
        sr, ss = (ar < 0.10), (as_ < 0.10)
        fdp_r = float(p0r * 0.10)          # BH at q<0.10 controls FDR at q; Storey scales it by pi0
        fdp_s = float(p0s * 0.10)
        p_contaminated = 1 - (1 - fdp_r) * (1 - fdp_s)    # reviewer's independence assumption
        expected_rev = 0.5 * p_contaminated * n_both
        exp[label] = {
            "pi0_Rest": p0r, "pi0_Stim48hr": p0s,
            "fdp_Rest": fdp_r, "fdp_Stim48hr": fdp_s,
            "p_at_least_one_null": float(p_contaminated),
            "expected_noise_reversals": float(expected_rev),
            "observed_reversals": n_rev,
            "observed_minus_expected": float(n_rev - expected_rev),
            "fraction_of_observed_explained_by_noise": float(expected_rev / n_rev),
            "n_significant_Rest": int(sr.sum()), "n_significant_Stim48hr": int(ss.sum()),
        }
    out["expected_noise_reversals"] = exp

    # high-magnitude subset: boundary noise cannot produce large effects in both states
    for thr in (0.25, 0.5, 1.0):
        hm = both & (np.abs(lr) > thr) & (np.abs(ls) > thr)
        hmr = hm & (np.sign(lr) != np.sign(ls))
        out.setdefault("high_magnitude", {})[f"min|lfc|>{thr}"] = {
            "both_significant": int(hm.sum()), "reversing": int(hmr.sum()),
            "reversal_rate": float(hmr.sum() / hm.sum()) if hm.sum() else None}

    OUT.write_text(json.dumps(out, indent=1))
    print(json.dumps({k: v for k, v in out.items() if k != "pi0"}, indent=1))
    for st in STATES:
        print(f"pi0[{st}] lambda0.5={pi0[st]['pi0_lambda_0.5']:.4f} "
              f"smoothed={pi0[st]['pi0_smoothed_upper_half']:.4f}")


if __name__ == "__main__":
    main()
