#!/usr/bin/env python3
"""A4: magnitude- AND precision-matched recurrence in Arce (R2.2, R3.4).

What the reviewers asked for, and what the submission already had.

The submission matched stable control edges to reversal edges 1:1 within regulator on
`minmag`, the weaker-endpoint |log2FC|, and reported a matched Mantel-Haenszel odds ratio of
3.13 (cluster bootstrap 2.07-4.91) against an unmatched 3.23. Reviewer 2 (comment 2) and
Reviewer 3 (comment 4) ask for three further things:

  1. match on standard error as well as magnitude, because a stable edge measured imprecisely
     flips in an independent experiment for the same reason a small one does;
  2. state the 50% random-sign baseline next to the reversal arm's flip rate, so the reader can
     see how far recurrence sits above chance rather than only how far it sits above the
     control arm;
  3. separate "replication" into levels instead of reporting sign agreement alone.

Level 1 is directional recurrence: the Arce endpoints carry opposite signs. It is the weakest
level and the one the submission used. Level 2 adds that at least one Arce endpoint is itself
significant, so the flip is not between two numbers that are both indistinguishable from zero.
Level 3 is the strongest: Arce's own interaction contrast, (stim - rest) divided by the
standard error of that difference, is significant after BH correction, and the signs oppose.
Level 3 is the test that asks Arce whether the edge is state-dependent, rather than asking
whether two separately estimated endpoints happen to disagree.

A continuous concordance is reported alongside, because a correlation between our interaction
contrast and Arce's uses every edge and does not depend on any threshold.

All inference clusters on REGULATOR. Edges sharing a regulator share the perturbation, the
cells and the knockdown efficiency, so edge-level intervals would be far too narrow. Arce's
28-gene library was selected for state-specific effects, so no genome-wide rate is estimable
here; only the contrast between the two arms within a regulator is.

Writes data/revision/arce_matched_recurrence.json
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy import stats

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT / "scripts"), str(ROOT / "scripts/analysis")]
import arce_stats as S  # noqa: E402  the published estimator, reused not reimplemented

EDGES = ROOT / "data/arce/arce_validation_edges.csv.gz"
CENSUS = ROOT / "data/census/census_master_edges.csv.gz"
PUBLISHED = ROOT / "data/arce/arce_validation_results.json"
OUT = ROOT / "data/revision/arce_matched_recurrence.json"

N_BOOT = 10000
CALIPER_SD = 0.25          # nearest neighbour must sit within a quarter SD on BOTH axes


def load() -> pd.DataFrame:
    e = pd.read_csv(EDGES)
    assert len(e) == 4876, len(e)
    e["kind"] = e.our_kind
    e["arce_flip"] = e.arce_flipped.astype(bool)

    c = pd.read_csv(CENSUS, usecols=["regulator", "target_ensg", "lfc_Rest", "se_Rest",
                                     "lfc_Stim48", "se_Stim48", "is_self"])
    c = c[~c.is_self.astype(bool)]
    m = e.merge(c, on=["regulator", "target_ensg"], how="left", validate="many_to_one")
    assert len(m) == len(e), (len(m), len(e))
    assert m.se_Rest.notna().all() and m.se_Stim48.notna().all(), \
        f"{int(m.se_Rest.isna().sum())} edges did not join to the census"
    # the exported table and the census must agree on the effects themselves
    assert np.allclose(m.our_lfc_Rest, m.lfc_Rest, atol=1e-6)
    assert np.allclose(m.our_lfc_Stim48hr, m.lfc_Stim48, atol=1e-6)

    # weaker endpoint: the one that makes the edge look like a reversal
    rest_is_weaker = m.our_lfc_Rest.abs() <= m.our_lfc_Stim48hr.abs()
    m["se_weak"] = np.where(rest_is_weaker, m.se_Rest, m.se_Stim48)
    assert np.allclose(m.minmag,
                       np.minimum(m.our_lfc_Rest.abs(), m.our_lfc_Stim48hr.abs()), atol=1e-9)
    assert (m.se_weak > 0).all()

    # our own interaction contrast, and Arce's
    m["our_delta"] = m.our_lfc_Stim48hr - m.our_lfc_Rest
    m["arce_delta"] = m.arce_effect_stim - m.arce_effect_rest
    m["arce_delta_se"] = np.hypot(m.arce_se_rest, m.arce_se_stim)
    m["arce_delta_z"] = m.arce_delta / m.arce_delta_se
    return m


def bh(p: np.ndarray) -> np.ndarray:
    p = np.asarray(p, float)
    n = len(p)
    o = np.argsort(p)
    q = np.empty(n)
    q[o] = np.minimum.accumulate((p[o] * n / np.arange(1, n + 1))[::-1])[::-1]
    return np.clip(q, 0, 1)


def match2d(df: pd.DataFrame, cols=("log_minmag", "log_se_weak"), k=1,
            caliper_sd=CALIPER_SD, reg_col="regulator") -> pd.DataFrame:
    """1:k nearest-neighbour match of stable edges to each reversal edge, within regulator,
    on BOTH axes at once.

    The axes are standardised over the whole dataset before matching so that a caliper means
    the same thing on each, and the caliper is applied per axis rather than to the Euclidean
    distance: a neighbour that matches perfectly on magnitude but sits two standard deviations
    away on precision is not a usable control, and a single combined distance would admit it.
    Index labels are collected, never row-frames, because .to_frame().T casts the whole row to
    object dtype and silently breaks the downstream numerics.
    """
    keep = []
    for _, d in df.groupby(reg_col):
        rev, stab = d[d.kind == "rev"], d[d.kind == "stable"]
        if len(rev) == 0 or len(stab) == 0:
            continue
        used: set = set()
        for ridx, row in rev.iterrows():
            avail = stab[~stab.index.isin(used)]
            if len(avail) == 0:
                break
            within = np.ones(len(avail), bool)
            d2 = np.zeros(len(avail))
            for c in cols:
                diff = (avail[c] - row[c]).abs().to_numpy()
                within &= diff <= caliper_sd
                d2 += diff ** 2
            avail = avail[within]
            if len(avail) == 0:
                continue
            take = list(pd.Series(np.sqrt(d2[within]), index=avail.index)
                        .nsmallest(min(k, len(avail))).index)
            used.update(take)
            keep.append(ridx)
            keep.extend(take)
    if not keep:
        return df.iloc[0:0]
    return df.loc[keep].reset_index(drop=True)


def cluster_boot(df: pd.DataFrame, fn, n_boot=N_BOOT, seed=0, reg_col="regulator"):
    """Resample REGULATORS with replacement and recompute fn on the pooled rows."""
    rng = np.random.default_rng(seed)
    regs = df[reg_col].unique()
    by = {r: df[df[reg_col] == r] for r in regs}
    vals = []
    for _ in range(n_boot):
        pick = rng.choice(regs, size=len(regs), replace=True)
        v = fn(pd.concat([by[r] for r in pick], ignore_index=True))
        if v is not None and np.isfinite(v):
            vals.append(v)
    return np.array(vals)


def arm_rates(d: pd.DataFrame, col: str) -> dict:
    rev, st = d[d.kind == "rev"], d[d.kind == "stable"]
    tabs = S.strata_tables(d, flip_col=col)
    return {
        "n_rev": int(len(rev)), "n_stable": int(len(st)),
        "rev_rate": float(rev[col].mean()) if len(rev) else None,
        "stable_rate": float(st[col].mean()) if len(st) else None,
        "or_mh": float(S.mh_odds_ratio(tabs)),
        "cmh_p_edge_level": float(S.cmh_test(tabs)[1]),
    }


def main() -> None:
    OUT.parent.mkdir(parents=True, exist_ok=True)
    E = load()
    pub = json.loads(PUBLISHED.read_text())

    out = {
        "_what": "magnitude- and SE-matched recurrence, plus graded replication levels",
        "_inference": ("every interval is a bootstrap over REGULATORS, not edges; Arce's "
                       "28-gene library was selected for state-specific effects, so only the "
                       "within-regulator contrast between arms is estimable"),
        "datasets": {},
    }

    for ds in ("perturbseq", "bulk"):
        d = E[E.arce_dataset == ds].copy()
        d["log_minmag"] = np.log10(d.minmag.clip(lower=1e-4))
        d["log_se_weak"] = np.log10(d.se_weak.clip(lower=1e-4))
        for c in ("log_minmag", "log_se_weak"):
            d[c] = (d[c] - d[c].mean()) / d[c].std(ddof=0)

        # Arce's own interaction contrast, BH-corrected within the dataset
        p_int = 2 * stats.norm.sf(np.abs(d.arce_delta_z))
        d["arce_int_q"] = bh(p_int)
        d["rep_L1"] = d.arce_flip
        d["rep_L2"] = d.arce_flip & (d[["arce_padj_rest", "arce_padj_stim"]].min(axis=1) < 0.05)
        d["rep_L3"] = d.arce_flip & (d.arce_int_q < 0.05)

        entry: dict = {"n_edges": int(len(d)), "n_regulators": int(d.regulator.nunique())}

        # ---- reproduce the published unmatched and 1-D matched numbers before changing anything
        tabs = S.strata_tables(d)
        or_unmatched = float(S.mh_odds_ratio(tabs))
        m1 = S.match_within_regulator(d, on="minmag", k=1)
        or_m1 = float(S.mh_odds_ratio(S.strata_tables(m1)))
        assert abs(or_unmatched - pub[ds]["or_mh"]) < 1e-9, (or_unmatched, pub[ds]["or_mh"])
        assert abs(or_m1 - pub[ds]["matched"]["or_mh"]) < 1e-9, (or_m1, pub[ds]["matched"]["or_mh"])
        entry["reproduced_published"] = {"or_unmatched": or_unmatched,
                                         "or_matched_magnitude_only": or_m1}

        # ---- 1. magnitude AND precision matched
        m2 = match2d(d)
        mr, ms = m2[m2.kind == "rev"], m2[m2.kind == "stable"]
        matched = arm_rates(m2, "arce_flip")
        matched["caliper_sd"] = CALIPER_SD
        matched["n_rev_unmatched_dropped"] = int((d.kind == "rev").sum() - len(mr))
        matched["balance"] = {
            "minmag_mwu_p": float(stats.mannwhitneyu(mr.minmag, ms.minmag).pvalue),
            "se_weak_mwu_p": float(stats.mannwhitneyu(mr.se_weak, ms.se_weak).pvalue),
            "minmag_median_rev": float(mr.minmag.median()),
            "minmag_median_stable": float(ms.minmag.median()),
            "se_weak_median_rev": float(mr.se_weak.median()),
            "se_weak_median_stable": float(ms.se_weak.median()),
        }
        # the imbalance the matching is there to remove, measured before matching
        ur, us = d[d.kind == "rev"], d[d.kind == "stable"]
        matched["imbalance_before_matching"] = {
            "minmag_median_rev": float(ur.minmag.median()),
            "minmag_median_stable": float(us.minmag.median()),
            "se_weak_median_rev": float(ur.se_weak.median()),
            "se_weak_median_stable": float(us.se_weak.median()),
            "minmag_mwu_p": float(stats.mannwhitneyu(ur.minmag, us.minmag).pvalue),
            "se_weak_mwu_p": float(stats.mannwhitneyu(ur.se_weak, us.se_weak).pvalue),
        }
        if m2.regulator.nunique() >= 3:
            ors = cluster_boot(m2, lambda x: S.mh_odds_ratio(S.strata_tables(x)), seed=11)
            matched["cluster_boot_ci"] = [float(x) for x in np.percentile(ors, [2.5, 97.5])]
            matched["cluster_boot_p_le1"] = float((ors <= 1).mean())
        entry["matched_magnitude_and_se"] = matched

        # ---- 2. the 50% random-sign baseline
        rev_all = d[d.kind == "rev"]
        bt = stats.binomtest(int(rev_all.arce_flip.sum()), len(rev_all), 0.5)
        base = {
            "random_sign_baseline": 0.5,
            "rev_flip_rate": float(rev_all.arce_flip.mean()),
            "rev_flip_binom_p_vs_0.5_edge_level": float(bt.pvalue),
            "matched_stable_flip_rate": matched["stable_rate"],
        }
        if d.regulator.nunique() >= 3:
            rb = cluster_boot(d[d.kind == "rev"], lambda x: float(x.arce_flip.mean()), seed=12)
            base["rev_flip_cluster_boot_ci"] = [float(x) for x in np.percentile(rb, [2.5, 97.5])]
            base["rev_flip_cluster_boot_p_ge_0.5"] = float((rb >= 0.5).mean())

        # How many of our reversal calls are genuinely state-dependent, read off the two arms.
        # Treat the reversal arm as a mixture: a fraction f of edges really do change sign and
        # therefore flip in Arce with probability q, and the remaining 1 - f behave like the
        # matched control arm and flip at its rate s. Then rev = f*q + (1 - f)*s, so
        # f = (rev - s) / (q - s). Setting q = 1 gives the SMALLEST f consistent with the two
        # observed rates: Arce is a different platform at a different timepoint, so q < 1 and
        # the true fraction is higher. This is a floor, not an estimate of the census-wide rate,
        # which these 28 selected genes cannot support.
        s = matched["stable_rate"]
        r = matched["rev_rate"]
        base["mixture_floor"] = {
            "_assumption": "q = 1 (a true reversal always flips in Arce); q < 1 raises f",
            "stable_arm_flip_rate_s": s,
            "reversal_arm_flip_rate_r": r,
            "fraction_genuinely_state_dependent_floor": float((r - s) / (1.0 - s)),
        }
        if d.regulator.nunique() >= 3:
            def _f(x):
                rr = x[x.kind == "rev"].arce_flip
                ss = x[x.kind == "stable"].arce_flip
                if not len(rr) or not len(ss):
                    return None
                return float((rr.mean() - ss.mean()) / (1.0 - ss.mean()))
            fb = cluster_boot(m2, _f, n_boot=2000, seed=15)
            base["mixture_floor"]["cluster_boot_ci"] = [float(x) for x in
                                                        np.percentile(fb, [2.5, 97.5])]
        entry["chance_baseline"] = base

        # ---- 3. graded replication levels, on the matched set and on everything
        entry["replication_levels"] = {}
        for lvl, label in (("rep_L1", "directional recurrence: Arce endpoints oppose"),
                           ("rep_L2", "plus at least one Arce endpoint significant (padj<0.05)"),
                           ("rep_L3", "plus Arce's own interaction contrast significant (q<0.05)")):
            rec = {"_definition": label,
                   "all_edges": arm_rates(d, lvl),
                   "matched": arm_rates(m2, lvl)}
            if m2.regulator.nunique() >= 3:
                o = cluster_boot(m2, lambda x, c=lvl: S.mh_odds_ratio(S.strata_tables(x, flip_col=c)),
                                 seed=13)
                rec["matched"]["cluster_boot_ci"] = [float(x) for x in np.percentile(o, [2.5, 97.5])]
                rec["matched"]["cluster_boot_p_le1"] = float((o <= 1).mean())
            entry["replication_levels"][lvl] = rec

        # ---- 4. continuous concordance of the interaction contrasts, no threshold anywhere
        conc = {}
        for sub, name in ((d, "all"), (d[d.kind == "rev"], "rev"), (d[d.kind == "stable"], "stable")):
            if len(sub) < 10:
                continue
            pr, pp = stats.pearsonr(sub.our_delta, sub.arce_delta)
            sr, sp = stats.spearmanr(sub.our_delta, sub.arce_delta)
            rec = {"n": int(len(sub)), "pearson_r": float(pr), "pearson_p_edge_level": float(pp),
                   "spearman_rho": float(sr), "spearman_p_edge_level": float(sp),
                   "sign_agreement_of_delta": float((np.sign(sub.our_delta) ==
                                                     np.sign(sub.arce_delta)).mean())}
            if sub.regulator.nunique() >= 3:
                b = cluster_boot(sub, lambda x: float(stats.spearmanr(x.our_delta,
                                                                     x.arce_delta).statistic),
                                 n_boot=2000, seed=14)
                rec["spearman_cluster_boot_ci"] = [float(x) for x in np.percentile(b, [2.5, 97.5])]
                rec["spearman_cluster_boot_p_le0"] = float((b <= 0).mean())
            conc[name] = rec
        entry["continuous_concordance"] = conc

        # ---- 5. does recurrence improve where our own evidence is strongest?
        # R3.4 asks this directly. Both strata are defined on OUR data only, never on Arce, so
        # the comparison is not circular. The matched control arm is re-struck inside each
        # stratum, because a high-magnitude reversal must be compared with a high-magnitude
        # control, not with the whole control pool.
        strat = {}
        for thr in (0.0, 0.25, 0.5, 1.0):
            sub = d[(d.minmag > thr) | (thr == 0.0)]
            srev = sub[sub.kind == "rev"]
            if len(srev) < 10:
                continue
            sm_ = match2d(sub)
            if (sm_.kind == "rev").sum() < 10 or (sm_.kind == "stable").sum() < 10:
                continue
            rec = {"n_rev": int(len(srev)), "rev_flip_rate": float(srev.arce_flip.mean()),
                   "matched": arm_rates(sm_, "arce_flip"),
                   "matched_L3": arm_rates(sm_, "rep_L3")}
            strat[f"minmag>{thr}"] = rec
        entry["recurrence_by_our_magnitude"] = strat

        dr = {}
        for v, name in ((1, "donor_reproduced"), (0, "not_donor_reproduced")):
            sub = d[(d.kind == "rev") & (d.donor_reproduced == v)]
            if len(sub) == 0:
                continue
            dr[name] = {"n_rev": int(len(sub)), "flip_rate": float(sub.arce_flip.mean()),
                        "L3_rate": float(sub.rep_L3.mean())}
        if len(dr) == 2:
            a_ = d[(d.kind == "rev") & (d.donor_reproduced == 1)].arce_flip
            b_ = d[(d.kind == "rev") & (d.donor_reproduced == 0)].arce_flip
            dr["fisher_p_edge_level"] = float(stats.fisher_exact(
                [[int(a_.sum()), len(a_) - int(a_.sum())],
                 [int(b_.sum()), len(b_) - int(b_.sum())]]).pvalue)
        entry["recurrence_by_donor_reproducibility"] = dr

        # ---- 6. what on ARCE's side drives whether a reversal recurs
        # Abundance, precision and our own magnitude, on the reversal edges only, so the model
        # describes recurrence among candidates rather than re-deriving the arm contrast.
        rv = d[d.kind == "rev"].copy()
        rv["log_basemean"] = np.log10(rv.arce_basemean_rest.clip(lower=1e-3))
        rv["log_arce_se"] = np.log10(rv.arce_delta_se.clip(lower=1e-6))
        cols = ["log_minmag", "log_basemean", "log_arce_se"]
        Xr = rv[cols].copy()
        for c in cols:
            Xr[c] = (Xr[c] - Xr[c].mean()) / Xr[c].std(ddof=0)
        Xr = sm.add_constant(Xr)
        try:
            mod = sm.GLM(rv.arce_flip.astype(float).to_numpy(),
                         Xr.to_numpy(float), family=sm.families.Binomial()).fit()
            entry["recurrence_covariates"] = {
                "_note": ("logistic on reversal edges only; predictors standardised, so each "
                          "coefficient is the log-odds change per SD"),
                "n": int(len(rv)),
                "terms": {n: {"log_odds_per_sd": float(b), "p": float(p)}
                          for n, b, p in zip(["intercept"] + cols, mod.params, mod.pvalues)}}
        except Exception as exc:          # a singular design is a result, not a crash
            entry["recurrence_covariates"] = {"_failed": repr(exc)}

        out["datasets"][ds] = entry

    OUT.write_text(json.dumps(out, indent=1))

    for ds, e in out["datasets"].items():
        m = e["matched_magnitude_and_se"]
        print(f"\n=== {ds} ===")
        print(f"  published unmatched OR {e['reproduced_published']['or_unmatched']:.3f}, "
              f"magnitude-matched {e['reproduced_published']['or_matched_magnitude_only']:.3f} "
              "(both reproduced)")
        print(f"  magnitude+SE matched OR {m['or_mh']:.3f} "
              f"{m.get('cluster_boot_ci')}  n_rev={m['n_rev']} n_stable={m['n_stable']} "
              f"(dropped {m['n_rev_unmatched_dropped']} reversals with no control in caliper)")
        print(f"  balance after matching: minmag p={m['balance']['minmag_mwu_p']:.3f}, "
              f"se p={m['balance']['se_weak_mwu_p']:.3f}")
        b = e["chance_baseline"]
        print(f"  reversal flip rate {b['rev_flip_rate']:.3f} vs 0.50 chance vs "
              f"{b['matched_stable_flip_rate']:.3f} matched control")
        mf = b["mixture_floor"]
        print(f"  mixture floor: >={mf['fraction_genuinely_state_dependent_floor']:.3f} of "
              f"reversal calls genuinely state-dependent {mf.get('cluster_boot_ci')}")
        for lvl, rec in e["replication_levels"].items():
            mm = rec["matched"]
            print(f"  {lvl}: matched OR {mm['or_mh']:.2f} {mm.get('cluster_boot_ci')} "
                  f"rev {mm['rev_rate']:.3f} vs stable {mm['stable_rate']:.3f}")
        c = e["continuous_concordance"].get("all")
        if c:
            print(f"  continuous: spearman {c['spearman_rho']:.3f} "
                  f"{c.get('spearman_cluster_boot_ci')} on n={c['n']}")
        for k, v in e["recurrence_by_our_magnitude"].items():
            print(f"  {k:12s} n_rev={v['n_rev']:4d}  matched OR {v['matched']['or_mh']:5.2f} "
                  f"(rev {v['matched']['rev_rate']:.3f} vs {v['matched']['stable_rate']:.3f}), "
                  f"L3 OR {v['matched_L3']['or_mh']:5.2f}")
        dr = e["recurrence_by_donor_reproducibility"]
        if "donor_reproduced" in dr and "not_donor_reproduced" in dr:
            print(f"  donor-reproduced {dr['donor_reproduced']['n_rev']} edges flip "
                  f"{dr['donor_reproduced']['flip_rate']:.3f} vs "
                  f"{dr['not_donor_reproduced']['flip_rate']:.3f} for the rest "
                  f"(p={dr.get('fisher_p_edge_level', float('nan')):.3g})")
        rc = e.get("recurrence_covariates", {}).get("terms")
        if rc:
            print("  recurrence covariates (log-odds per SD): " + ", ".join(
                f"{k}={v['log_odds_per_sd']:+.3f} (p={v['p']:.3g})"
                for k, v in rc.items() if k != "intercept"))
    print(f"\nwrote {OUT.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
