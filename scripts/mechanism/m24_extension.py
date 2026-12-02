#!/usr/bin/env python3
"""M24 extension: promoter architecture and induction across ALL regulators (tier 1), and the
CpG-island interaction between co-activators (CCNC + six SAGA subunits) and all other regulators
(tier 2). Logged with M24; computed after the sealed M24 primary results.

Census non-self edges with target promoter features (m24_target_promoter_features.tsv); strata =
regulator x target baseMean_Rest quartile (quartiles over all such edges).
  tier 1   Mantel-Haenszel OR for TATA box and for no CpG island, and mean peak-induction difference,
           reversal versus stable edges, for all regulators and for all non-co-activator
           regulators; two-sided permutation p (reversal labels shuffled within strata, B = 10,000).
  tier 2   interaction OR = OR(no CGI | co-activators) / OR(no CGI | all other regulators). Null:
           random sets of 7 regulators drawn from the 38 regulators with >= 30 reversals (burden
           comparable to the co-activators), each against all remaining regulators (B = 10,000).
           95% intervals from regulator-cluster bootstrap (2,000). The same is reported for TATA.

Writes data/mechanism/m24_extension.json
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts/mechanism"))
from m24_coactivator_promoter import COACT, SEED  # noqa: E402

CENSUS = ROOT / "data/census/census_master_edges.csv.gz"
FEAT = ROOT / "data/mechanism/m24_target_promoter_features.tsv"
OUT = ROOT / "data/mechanism/m24_extension.json"
B_PERM, B_SET, B_BOOT, POOL_MIN_REV = 10000, 10000, 2000, 30


def stratum_terms(rev, x, strata, n_strata):
    """Per-stratum Mantel-Haenszel numerator and denominator terms."""
    n = np.bincount(strata, minlength=n_strata).astype(float)
    a = np.bincount(strata, rev & x, n_strata); b = np.bincount(strata, rev & ~x, n_strata)
    c = np.bincount(strata, ~rev & x, n_strata); d = np.bincount(strata, ~rev & ~x, n_strata)
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(n > 0, a * d / n, 0.0), np.where(n > 0, b * c / n, 0.0)


def main() -> None:
    rng = np.random.default_rng(SEED)
    e = pd.read_csv(CENSUS, usecols=["regulator", "target_ensg", "is_self", "kind", "baseMean_Rest"])
    e = e[~e["is_self"]].merge(pd.read_csv(FEAT, sep="\t"), left_on="target_ensg", right_on="ensg", how="inner")
    e["q"] = pd.qcut(e["baseMean_Rest"].rank(method="first"), 4, labels=False)
    e["stratum"] = pd.factorize(e["regulator"] + "_" + e["q"].astype(str))[0]
    regs = sorted(e["regulator"].unique()); rid = {r: i for i, r in enumerate(regs)}
    e["rid"] = e["regulator"].map(rid)
    rev = e["kind"].eq("rev").to_numpy(); strata = e["stratum"].to_numpy(); K = strata.max() + 1
    feats = {"TATA": e["has_TATA"].to_numpy(bool), "no_CGI": ~e["has_CGI"].to_numpy(bool)}
    burst = e["burst"].to_numpy(float)
    coact = e["regulator"].isin(COACT).to_numpy()
    s2r = np.zeros(K, int); s2r[strata] = e["rid"].to_numpy()          # stratum -> regulator

    def tier1(mask, labels):
        out = {}
        for k, x in feats.items():
            num, den = stratum_terms(labels[mask], x[mask], strata[mask], K)
            out[k] = num.sum() / den.sum()
        out["burst"] = burst[mask][labels[mask]].mean() - burst[mask][~labels[mask]].mean()
        return out
    masks = {"all_regulators": np.ones(len(e), bool), "non_coactivator_regulators": ~coact}
    obs = {m: tier1(mk, rev) for m, mk in masks.items()}
    # within-strata shuffles of the reversal labels (lexsort: random key within stratum blocks)
    order = np.argsort(strata, kind="stable"); sblk = strata[order]
    null = {m: {k: np.empty(B_PERM) for k in ("TATA", "no_CGI", "burst")} for m in masks}
    for b in range(B_PERM):
        sh = order[np.lexsort((rng.random(len(order)), sblk))]
        perm = np.empty_like(rev); perm[order] = rev[sh]
        for m, mk in masks.items():
            for k, v in tier1(mk, perm).items():
                null[m][k][b] = v
    tier1_out = {}
    for m in masks:
        tier1_out[m] = {"edges": int(masks[m].sum()), "reversals": int(rev[masks[m]].sum())}
        for k in ("TATA", "no_CGI", "burst"):
            nl = null[m][k]; o = obs[m][k]
            lo = (1 + np.sum(nl <= o)) / (B_PERM + 1); hi = (1 + np.sum(nl >= o)) / (B_PERM + 1)
            tier1_out[m][k] = {"observed": float(o), "null_median": float(np.median(nl)),
                               "p_two_sided": float(min(1, 2 * min(lo, hi)))}
        tier1_out[m]["share_TATA_rev_vs_stable_pct"] = [float(100 * feats["TATA"][masks[m] & rev].mean()),
                                                        float(100 * feats["TATA"][masks[m] & ~rev].mean())]
        tier1_out[m]["burst_rev_vs_stable_mean"] = [float(burst[masks[m] & rev].mean()),
                                                    float(burst[masks[m] & ~rev].mean())]

    # tier 2: per-regulator MH sums, so any regulator set's OR is a ratio of sums
    nrev = pd.Series(rev).groupby(e["rid"].to_numpy()).sum().reindex(range(len(regs)), fill_value=0).to_numpy()
    pool = np.flatnonzero(nrev >= POOL_MIN_REV)
    co_ids = np.array([rid[r] for r in COACT])
    assert set(co_ids) <= set(pool), "every co-activator should be in the >=30-reversal pool"
    tier2 = {"pool_size": int(len(pool)), "pool_min_reversals": POOL_MIN_REV}
    for k, x in feats.items():
        num_s, den_s = stratum_terms(rev, x, strata, K)
        num_r = np.bincount(s2r, num_s, len(regs)); den_r = np.bincount(s2r, den_s, len(regs))
        tot_n, tot_d = num_r.sum(), den_r.sum()

        def ratio(ids):
            sn, sd = num_r[ids].sum(), den_r[ids].sum()
            return (sn / sd) / ((tot_n - sn) / (tot_d - sd)), sn / sd, (tot_n - sn) / (tot_d - sd)
        inter, or_co, or_rest = ratio(co_ids)
        nl = np.array([np.log(ratio(rng.choice(pool, len(co_ids), replace=False))[0]) for _ in range(B_SET)])
        hi = (1 + np.sum(nl >= np.log(inter))) / (B_SET + 1); lo = (1 + np.sum(nl <= np.log(inter))) / (B_SET + 1)
        others = np.setdiff1d(np.arange(len(regs)), co_ids)
        boots = []
        for _ in range(B_BOOT):
            bc = rng.choice(co_ids, len(co_ids)); bo = rng.choice(others, len(others))
            a = num_r[bc].sum() / den_r[bc].sum(); c = num_r[bo].sum() / den_r[bo].sum()
            boots.append([a, c, a / c])
        boots = np.array(boots)
        tier2[k] = {"or_coactivators": float(or_co), "or_other_regulators": float(or_rest),
                    "interaction_or": float(inter),
                    "ci95_coactivators": np.nanquantile(boots[:, 0], [0.025, 0.975]).tolist(),
                    "ci95_other_regulators": np.nanquantile(boots[:, 1], [0.025, 0.975]).tolist(),
                    "ci95_interaction": np.nanquantile(boots[:, 2], [0.025, 0.975]).tolist(),
                    "p_one_sided_greater": float(hi), "p_two_sided": float(min(1, 2 * min(hi, lo))),
                    "null_median_interaction": float(np.exp(np.median(nl)))}
    out = {"_what": "M24 extension: tier-1 all-regulator tests and tier-2 co-activator interaction",
           "seed": SEED, "B_perm": B_PERM, "B_sets": B_SET, "B_boot": B_BOOT,
           "tier1": tier1_out, "tier2_interaction": tier2}
    OUT.write_text(json.dumps(out, indent=1, default=float))
    print(json.dumps(out, indent=1, default=float))


if __name__ == "__main__":
    main()
