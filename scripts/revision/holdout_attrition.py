#!/usr/bin/env python3
"""B1(i): discovery-to-validation attrition for the disjoint donor-pair holdout (R2.2, R3.2).

The published holdout (scripts/holdout.py, data/holdout/holdout_donors_results.json)
reports 166 unique reversal edges from 26 regulators, 76.5% reproducing both endpoint signs.
That denominator is conditional: holdout.py records an edge only when it is significant at
both endpoints in the held-out donor pair as well. The reviewers ask for the full chain:
  (i)   how many discovery-pair reversals there were,
  (ii)  what fraction was significant at all in the held-out pair, and
  (iii) the same statistics for stable edges matched on magnitude and standard error.

This script re-reads the same donor-pair fits with the same eligibility, folds and
self-target mask as holdout.py, but keeps every discovery-pair edge, not only the testable
ones. Guard before anything new: the testable subset it finds must equal holdout.py's edge
table row for row (key and reproduction call), so the extension cannot drift from the
published analysis. holdout.py itself was rerun into a scratch root first and reproduced
its committed outputs byte for byte (edges csv) and key for key (results JSON).

Also reports, without any significance requirement in the held-out pair, how often both
endpoint signs match (random-sign expectation 25%), which is the unconditional reading the
reviewer asks for, and links the holdout edges back to the 4,379 census reversals.

Inputs: $CODEG_DATA_ROOT/GWCD4i.DE_stats.by_donors.h5mu (default ~/CoDEG_Tcell/data),
        GWCD4i.DE_stats.h5ad (candidate universe), data/holdout/holdout_donors_edges.csv.gz,
        data/census/census_master_edges.csv.gz
Output: data/revision/holdout_attrition.json, holdout_attrition_instances.csv.gz
"""
from __future__ import annotations

import itertools
import json
import os
import sys
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT / "scripts"), str(ROOT / "scripts/analysis")]
from regulator_universe import load_candidate_universe  # noqa: E402  same gate as holdout.py

DATA = Path(os.path.expanduser(os.environ.get("CODEG_DATA_ROOT", "~/CoDEG_Tcell/data")))
FILE = DATA / "GWCD4i.DE_stats.by_donors.h5mu"
OUT = ROOT / "data/revision"
PADJ = 0.10                     # holdout.py
CALIPER_SD = 0.25               # A4 (arce_matched_recurrence.py): per-axis caliper on log scale
N_BOOT = 5000
SEED = 20261124
rng = np.random.default_rng(SEED)


def dec(a):
    return np.array([x.decode() if isinstance(x, bytes) else str(x) for x in a])


def read_col(grp, name):
    x = grp[name]
    if isinstance(x, h5py.Group):
        return dec(x["categories"][:])[x["codes"][:]]
    return dec(x[:]) if x.dtype.kind in "OS" else x[:]


def load_modality(f, m, cand):
    g = f["mod"][m]
    ocond = read_col(g["obs"], "culture_condition")
    oens = read_col(g["obs"], "target_contrast")
    vids = dec(g["var"]["gene_ids"][:])
    want = {}
    for cond in ("Rest", "Stim48hr"):
        for ri in np.where(np.isin(oens, list(cand)) & (ocond == cond))[0]:
            want[(oens[ri], cond)] = ri
    rows = sorted(set(want.values()))
    ridx = {r: i for i, r in enumerate(rows)}
    L = {k: g["layers"][k][rows, :] for k in ("log_fc", "adj_p_value", "lfcSE")}
    out = {}
    for (ens, cond), ri in want.items():
        out.setdefault(ens, {})[cond] = {k: v[ridx[ri]] for k, v in L.items()}
    return out, vids


def cluster_ci(df: pd.DataFrame, col: str, n_boot: int = N_BOOT) -> list[float]:
    """Regulator-cluster bootstrap of a pooled rate (edges within a regulator are dependent)."""
    g = df.groupby("regulator")[col].agg(["sum", "size"])
    if len(g) < 2:
        return [float("nan"), float("nan")]
    s, n = g["sum"].to_numpy(float), g["size"].to_numpy(float)
    pick = rng.integers(0, len(g), size=(n_boot, len(g)))
    r = s[pick].sum(1) / n[pick].sum(1)
    return [round(float(x), 4) for x in np.percentile(r, [2.5, 97.5])]


def match2d(df: pd.DataFrame, cols=("z_logmag", "z_logse")) -> pd.DataFrame:
    """1:1 nearest stable per reversal within fold and regulator, per-axis caliper (as A4)."""
    keep, pair = [], []
    for _, d in df.groupby(["fold", "regulator_id"]):
        rev, stab = d[d.kind == "rev"], d[d.kind == "stable"]
        if len(rev) == 0 or len(stab) == 0:
            continue
        used: set = set()
        for ridx in rng.permutation(rev.index.to_numpy()):
            row = rev.loc[ridx]
            avail = stab[~stab.index.isin(used)]
            if len(avail) == 0:
                break
            within = np.ones(len(avail), bool)
            d2 = np.zeros(len(avail))
            for c in cols:
                diff = np.abs(avail[c].to_numpy() - row[c])
                within &= diff <= CALIPER_SD
                d2 += diff ** 2
            if not within.any():
                continue
            j = avail.index[within][np.argmin(d2[within])]
            used.add(j)
            keep += [ridx, j]
            pair += [ridx, ridx]
    m = df.loc[keep].copy()
    m["match_of"] = pair
    return m


def chain(d: pd.DataFrame) -> dict:
    """Attrition chain for one arm, instance level, with regulator-cluster intervals."""
    n = len(d)
    meas = d[d.measured]
    sig1 = meas[meas.sig_any_test]
    sig2 = meas[meas.sig_both_test]
    out = {
        "discovery_instances": int(n), "regulators": int(d.regulator.nunique()),
        "measured_both_endpoints_heldout": int(len(meas)),
        "significant_at_least_one_endpoint_heldout": int(len(sig1)),
        "frac_significant_at_least_one_of_discovery": round(len(sig1) / n, 4) if n else None,
        "significant_both_endpoints_heldout_testable": int(len(sig2)),
        "frac_testable_of_discovery": round(len(sig2) / n, 4) if n else None,
        "testable_regulators": int(sig2.regulator.nunique()),
        "both_signs_match_among_testable": round(float(sig2.both_match.mean()), 4) if len(sig2) else None,
        "both_signs_match_among_testable_ci": cluster_ci(sig2, "both_match") if len(sig2) else None,
        "both_signs_match_among_measured_unconditional": round(float(meas.both_match.mean()), 4) if len(meas) else None,
        "both_signs_match_among_measured_ci": cluster_ci(meas, "both_match") if len(meas) else None,
        "both_signs_match_among_significant_one_or_more": round(float(sig1.both_match.mean()), 4) if len(sig1) else None,
        "frac_testable_ci": cluster_ci(d.assign(_t=d.measured & d.sig_both_test), "_t"),
        "frac_significant_at_least_one_ci": cluster_ci(d.assign(_t=d.measured & d.sig_any_test), "_t"),
    }
    return out


def main() -> None:
    cand, meta = load_candidate_universe(f"{DATA}/GWCD4i.DE_stats.h5ad")
    cand_ids = tuple(cand.regulator_id.astype(str))
    sym = dict(zip(cand.regulator_id.astype(str), cand.regulator_symbol.astype(str)))
    assert len(cand_ids) == 618

    f = h5py.File(FILE, "r")
    mods = list(f["mod"].keys())
    assert len(mods) == 6, mods
    M, VIDS = {}, None
    for m in mods:
        M[m], vids = load_modality(f, m, cand_ids)
        assert VIDS is None or np.array_equal(vids, VIDS), m
        VIDS = vids
    self_col = {r: np.where(VIDS == r)[0] for r in cand_ids}

    pair_of = {m: set(m.split("_")) for m in mods}
    splits = [(a, b) for a, b in itertools.combinations(mods, 2) if pair_of[a].isdisjoint(pair_of[b])]
    folds = []
    for si, (a, b) in enumerate(splits):
        folds += [(a, b, si), (b, a, si)]
    assert len(folds) == 6

    recs = []
    for train, test, si in folds:
        for reg in cand_ids:
            dt, dv = M[train].get(reg, {}), M[test].get(reg, {})
            if not {"Rest", "Stim48hr"} <= set(dt) or not {"Rest", "Stim48hr"} <= set(dv):
                continue
            lR, lS = dt["Rest"]["log_fc"], dt["Stim48hr"]["log_fc"]
            aR, aS = dt["Rest"]["adj_p_value"], dt["Stim48hr"]["adj_p_value"]
            sR, sS = dt["Rest"]["lfcSE"], dt["Stim48hr"]["lfcSE"]
            sigT = (aR < PADJ) & (aS < PADJ) & np.isfinite(lR) & np.isfinite(lS)
            sigT[self_col.get(reg, [])] = False
            sgR, sgS = np.sign(lR), np.sign(lS)
            disc = sigT & (sgR != 0) & (sgS != 0)
            if not disc.any():
                continue
            vR, vS = dv["Rest"]["log_fc"], dv["Stim48hr"]["log_fc"]
            bR, bS = dv["Rest"]["adj_p_value"], dv["Stim48hr"]["adj_p_value"]
            idx = np.where(disc)[0]
            weak_rest = np.abs(lR[idx]) <= np.abs(lS[idx])
            rec = pd.DataFrame({
                "regulator_id": reg, "regulator": sym.get(reg, reg), "target_id": VIDS[idx],
                "split": si, "fold": f"{train}->{test}",
                "kind": np.where(sgR[idx] != sgS[idx], "rev", "stable"),
                "minmag": np.minimum(np.abs(lR[idx]), np.abs(lS[idx])),
                "se_weak": np.where(weak_rest, sR[idx], sS[idx]),
                "sRT": sgR[idx].astype(int), "sST": sgS[idx].astype(int),
                "lfc_Rest_test": vR[idx], "lfc_Stim48hr_test": vS[idx],
                "adjp_Rest_test": bR[idx], "adjp_Stim48hr_test": bS[idx],
            })
            recs.append(rec)
    D = pd.concat(recs, ignore_index=True)
    # self targets are masked in the held-out pair too (holdout.py masks both folds)
    D["measured"] = np.isfinite(D.lfc_Rest_test) & np.isfinite(D.lfc_Stim48hr_test)
    D["sigR_test"] = D.measured & (D.adjp_Rest_test < PADJ)
    D["sigS_test"] = D.measured & (D.adjp_Stim48hr_test < PADJ)
    D["sig_any_test"] = D.sigR_test | D.sigS_test
    D["sig_both_test"] = D.sigR_test & D.sigS_test
    D["both_match"] = D.measured & (np.sign(D.lfc_Rest_test) == D.sRT) & (np.sign(D.lfc_Stim48hr_test) == D.sST)
    D["repro"] = (D.sig_both_test & D.both_match).astype(int)

    # ---- guard: the testable subset must equal holdout.py's committed edge table ----
    H = pd.read_csv(ROOT / "data/holdout/holdout_donors_edges.csv.gz")
    key = ["regulator_id", "target_id", "fold", "kind"]
    mine = D[D.sig_both_test][key + ["repro"]].sort_values(key).reset_index(drop=True)
    theirs = H[key + ["repro"]].sort_values(key).reset_index(drop=True)
    assert len(mine) == len(theirs) == 72768, (len(mine), len(theirs))
    assert mine.equals(theirs), "testable subset differs from holdout.py output"
    rv_t = D[(D.kind == "rev") & D.sig_both_test]
    uni_t = rv_t.groupby(["regulator", "target_id"]).repro.mean()
    assert len(uni_t) == 166 and rv_t.regulator.nunique() == 26
    assert round((uni_t >= 0.5).mean(), 4) == 0.7651
    print("guard passed: testable subset == holdout.py (72,768 rows; 166 unique reversals, 26 regulators, 76.51%)")

    # ---- magnitude- and SE-matched stable edges, within fold and regulator ----
    for c, z in (("minmag", "z_logmag"), ("se_weak", "z_logse")):
        v = np.log(D[c].astype(float))
        D[z] = (v - v.mean()) / v.std()
    Mt = match2d(D)
    m_rev, m_st = Mt[Mt.kind == "rev"], Mt[Mt.kind == "stable"]
    rev_all = D[D.kind == "rev"]
    out: dict = {
        "_what": "B1(i) donor-pair holdout attrition: every discovery-pair edge, not only testable ones",
        "input_file": FILE.name, "padj": PADJ, "folds": len(folds), "seed": SEED,
        "guard": "testable subset equals data/holdout/holdout_donors_edges.csv.gz row for row",
        "random_sign_expectation_both_match": 0.25,
        "instance_level": {
            "reversals": chain(rev_all),
            "matched_stable": chain(m_st),
            "reversals_with_a_match": chain(m_rev),
            "all_stable_unmatched": chain(D[D.kind == "stable"]),
        },
        "matching": {
            "axes": ["log weaker-endpoint |log2FC| (discovery pair)", "log its lfcSE"],
            "caliper_sd_per_axis": CALIPER_SD, "within": "fold x regulator, 1:1 without replacement",
            "n_rev_discovery": int(len(rev_all)), "n_rev_matched": int(len(m_rev)),
            "balance_median_minmag_rev_vs_stable": [float(m_rev.minmag.median()), float(m_st.minmag.median())],
            "balance_median_se_rev_vs_stable": [float(m_rev.se_weak.median()), float(m_st.se_weak.median())],
        },
    }

    # ---- unique-edge level for reversals (the published 166 / 76.5% is unique-edge level) ----
    g = rev_all.groupby(["regulator", "regulator_id", "target_id"])
    U = pd.DataFrame({
        "n_disc_folds": g.size(),
        "measured_any": g.measured.any(),
        "sig_any": g.sig_any_test.any(),
        "testable": g.sig_both_test.any(),
        "uncond_match": g.apply(lambda x: x.loc[x.measured, "both_match"].mean() >= 0.5
                                if x.measured.any() else False, include_groups=False),
    }).reset_index()
    rep = rev_all[rev_all.sig_both_test].groupby(["regulator", "target_id"]).repro.mean()
    U = U.merge((rep >= 0.5).rename("repro").reset_index(), on=["regulator", "target_id"], how="left")
    assert int(U.testable.sum()) == 166 and int(U.repro.sum()) == 127
    out["unique_edge_level_reversals"] = {
        "discovery_pair_reversal_edges": int(len(U)), "regulators": int(U.regulator.nunique()),
        "measured_in_heldout": int(U.measured_any.sum()),
        "significant_at_least_one_endpoint": int(U.sig_any.sum()),
        "testable_significant_both": int(U.testable.sum()),
        "testable_regulators": int(U[U.testable].regulator.nunique()),
        "reproduce_both_signs_among_testable": int(U.repro.sum()),
        "both_signs_match_unconditional_among_measured": int(U[U.measured_any].uncond_match.sum()),
        "frac_unconditional": round(float(U[U.measured_any].uncond_match.mean()), 4),
        "frac_unconditional_ci": cluster_ci(U[U.measured_any].assign(_u=U.uncond_match.astype(int)), "_u"),
    }

    # ---- link to the 4,379 census reversals ----
    E = pd.read_csv(ROOT / "data/census/census_master_edges.csv.gz",
                    usecols=["regulator_ensg", "target_ensg", "is_self", "kind"])
    E = E[~E.is_self.astype(bool)]
    assert len(E) == 83489 and int((E.kind == "rev").sum()) == 4379
    C = E[E.kind == "rev"][["regulator_ensg", "target_ensg"]].rename(
        columns={"regulator_ensg": "regulator_id", "target_ensg": "target_id"})
    Uc = C.merge(U, on=["regulator_id", "target_id"], how="left")
    out["census_link"] = {
        "census_reversals": 4379,
        "census_regulators_in_holdout_universe": int(C.regulator_id.isin(cand_ids).sum()),
        "discovery_pair_reversal_in_at_least_one_fold": int(Uc.n_disc_folds.notna().sum()),
        "significant_at_least_one_endpoint_heldout": int(Uc.sig_any.eq(True).sum()),
        "testable": int(Uc.testable.eq(True).sum()),
        "reproduce_among_testable": int(Uc.repro.eq(True).sum()),
        "holdout_unique_reversals_that_are_census_reversals":
            int(U.merge(C, on=["regulator_id", "target_id"]).shape[0]),
        "holdout_testable_unique_that_are_census_reversals":
            int(U[U.testable].merge(C, on=["regulator_id", "target_id"]).shape[0]),
    }

    # census reversals that also reversed inside a donor pair, with their matched stable partners
    ckey = set(map(tuple, C[["regulator_id", "target_id"]].to_numpy()))
    is_c = [(r, t) in ckey for r, t in zip(Mt.regulator_id, Mt.target_id)]
    c_rev_idx = Mt[(Mt.kind == "rev") & np.array(is_c)].index
    c_pairs = Mt[Mt.match_of.isin(c_rev_idx)]
    out["census_reversal_subset_instance_level"] = {
        "_caution": ("NOT an independent test: census membership was called on all four donors, "
                     "including the held-out pair, so selecting census reversals uses held-out data"),
        "reversals": chain(c_pairs[c_pairs.kind == "rev"]),
        "matched_stable": chain(c_pairs[c_pairs.kind == "stable"]),
    }

    # Two-class reading of the unconditional rates (reported, not assumed): genuine reversals
    # re-occur like matched stable edges; mislabelled ones re-occur at <= the 25% random-sign rate.
    u_rev = out["instance_level"]["reversals_with_a_match"]["both_signs_match_among_measured_unconditional"]
    u_st = out["instance_level"]["matched_stable"]["both_signs_match_among_measured_unconditional"]
    out["two_class_reading"] = {
        "assumptions": "genuine reversals re-occur at the matched-stable rate; mislabelled ones at x in [0, 0.25]",
        "genuine_fraction_if_x_0.25": round((u_rev - 0.25) / (u_st - 0.25), 4),
        "genuine_fraction_if_x_0": round(u_rev / u_st, 4),
    }

    keep = ["regulator_id", "regulator", "target_id", "split", "fold", "kind", "minmag", "se_weak",
            "sRT", "sST", "lfc_Rest_test", "lfc_Stim48hr_test", "adjp_Rest_test", "adjp_Stim48hr_test",
            "measured", "sig_any_test", "sig_both_test", "both_match", "repro"]
    Mt.assign(in_matched_set=True)[keep + ["match_of"]].to_csv(
        OUT / "holdout_attrition_matched_pairs.csv.gz", index=False)
    D[D.kind == "rev"][keep].to_csv(OUT / "holdout_attrition_reversal_instances.csv.gz", index=False)
    (OUT / "holdout_attrition.json").write_text(json.dumps(out, indent=1, default=float))
    print(json.dumps(out, indent=1, default=float))


if __name__ == "__main__":
    main()
