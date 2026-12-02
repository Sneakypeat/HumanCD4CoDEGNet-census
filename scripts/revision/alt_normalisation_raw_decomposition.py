#!/usr/bin/env python3
"""Decompose the raw-count arm of B8 (R2 concern 4, R3 major 5).

alt_normalisation.py re-estimated 18,376 census edges of 37 regulators under CP10K, a
housekeeping (HK) reference and raw counts (RAW). HK kept reversals at the CP10K rate; RAW kept
80% overall but only 17% in the fifteen regulators chosen for the largest change in total UMI per
cell. This script asks whether that collapse is one number per regulator per state, the
knockdown's change in total RNA captured per cell, or something gene-specific.

The model under test is RAW_edge = CP10K_edge + s(regulator, state), where s is the regulator's
log2 total-UMI shift measured in pass 1 from total counts alone, before any edge was estimated.
If the model holds:
  1. the per-regulator offset median(RAW - CP10K) equals s (slope ~1);
  2. sign(CP10K + s) predicts the RAW sign of each reversal edge;
  3. removing s from RAW restores reversal survival to the CP10K rate.
Then, validated on the 37 regulators, the same model applied to the PUBLISHED effects of all
4,379 census reversals sizes how many would keep opposite signs in absolute per-cell counts.

Inputs (all in the repo): data/revision/alt_normalisation.json, alt_normalisation_edges.csv.gz,
alt_norm_pass1.shift.csv (pass-1 shift table from the HPC run), data/census/census_master_edges.csv.gz.
Output: data/revision/alt_normalisation_raw_decomposition.json
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[2]
REV = ROOT / "data/revision"
STATES = ("Rest", "Stim48hr")
PUB = {"Rest": "pub_lfc_Rest", "Stim48hr": "pub_lfc_Stim48"}
CENSUS_PUB = {"Rest": "lfc_Rest", "Stim48hr": "lfc_Stim48"}


def opposite(a: pd.Series, b: pd.Series) -> pd.Series:
    return np.sign(a) != np.sign(b)


def main() -> None:
    res = json.loads((REV / "alt_normalisation.json").read_text())
    R = pd.read_csv(REV / "alt_normalisation_edges.csv.gz")
    S = pd.read_csv(REV / "alt_norm_pass1.shift.csv")
    E = pd.read_csv(ROOT / "data/census/census_master_edges.csv.gz",
                    usecols=["regulator", "is_self", "kind", "lfc_Rest", "lfc_Stim48"])
    E = E[~E.is_self.astype(bool)]                     # same trans-edge filter as alt_normalisation.py

    # rerun guard: the B8 summary must be reproduced from the edge table before anything new
    rv = R[R.kind == "rev"]
    for arm in ("CP10K", "HK", "RAW"):
        fin = rv[[f"{arm}_Rest", f"{arm}_Stim48hr"]].notna().all(axis=1)
        v = float(opposite(rv[f"{arm}_Rest"], rv[f"{arm}_Stim48hr"])[fin].mean())
        assert abs(v - res["survival"][arm]["all"]["rev_opposite_signs"]) < 1e-12, (arm, v)
    assert len(E) == 83489 and int((E.kind == "rev").sum()) == 4379

    # s(regulator, state): mean over donors of the pass-1 log2 total-UMI shift
    s = S.groupby(["gene", "state"]).log2_umi_shift.mean().unstack("state")
    out: dict = {"_what": "RAW arm of B8 decomposed into CP10K plus one total-RNA term per regulator per state"}

    # 1. empirical offset vs measured shift
    rows = []
    for (g, why), d in R.groupby(["regulator", "why"]):
        for st in STATES:
            off = float(np.nanmedian(d[f"RAW_{st}"] - d[f"CP10K_{st}"]))
            rows.append({"regulator": g, "why": why, "state": st, "offset": off,
                         "shift": float(s.loc[g, st])})
    O = pd.DataFrame(rows).dropna()
    fit = stats.linregress(O["shift"], O["offset"])
    out["offset_vs_shift"] = {"n": int(len(O)), "slope": fit.slope, "intercept": fit.intercept,
                              "r": fit.rvalue,
                              "median_abs_residual": float(np.median(np.abs(
                                  O.offset - (fit.intercept + fit.slope * O["shift"]))))}
    out["shift_by_stratum"] = {w: {"median_abs_shift": float(d["shift"].abs().median()),
                                   "min_abs_shift": float(d["shift"].abs().min()),
                                   "max_abs_shift": float(d["shift"].abs().max())}
                               for w, d in O.groupby("why")}

    # 2 and 3. per-edge prediction and shift removal, reversal edges estimable in CP10K and RAW
    rv = rv.copy()
    for st in STATES:
        rv[f"s_{st}"] = s.reindex(rv.regulator)[st].to_numpy()
    cols = ["CP10K_Rest", "CP10K_Stim48hr", "RAW_Rest", "RAW_Stim48hr", "s_Rest", "s_Stim48hr"]
    rv = rv[rv[cols].notna().all(axis=1)]
    rv["cp_opp"] = opposite(rv.CP10K_Rest, rv.CP10K_Stim48hr)
    rv["raw_opp"] = opposite(rv.RAW_Rest, rv.RAW_Stim48hr)
    rv["pred_opp"] = opposite(rv.CP10K_Rest + rv.s_Rest, rv.CP10K_Stim48hr + rv.s_Stim48hr)
    rv["rawadj_opp"] = opposite(rv.RAW_Rest - rv.s_Rest, rv.RAW_Stim48hr - rv.s_Stim48hr)
    out["edges"] = {}
    for w, d in [("all", rv)] + list(rv.groupby("why")):
        out["edges"][w] = {
            "n_rev": int(len(d)),
            "cp10k_opposite": float(d.cp_opp.mean()),
            "raw_opposite": float(d.raw_opp.mean()),
            "raw_minus_shift_opposite": float(d.rawadj_opp.mean()),
            "predicted_raw_opposite": float(d.pred_opp.mean()),
            "prediction_matches_raw_per_edge": float((d.pred_opp == d.raw_opp).mean()),
        }

    # 4. census-wide: the same model on the published effects, validated on the 37 first
    rv["pubpred_opp"] = opposite(rv.pub_lfc_Rest + rv.s_Rest, rv.pub_lfc_Stim48 + rv.s_Stim48hr)
    out["published_model_validation"] = {
        "predicted_opposite": float(rv.pubpred_opp.mean()),
        "observed_raw_opposite": float(rv.raw_opp.mean()),
        "per_edge_agreement": float((rv.pubpred_opp == rv.raw_opp).mean()),
    }
    # per-regulator view of the validation, for the figure: 37 regulators, reversal shares
    P = rv.groupby(["regulator", "why"]).agg(
        n_rev=("raw_opp", "size"), cp10k_kept=("cp_opp", "mean"), raw_kept=("raw_opp", "mean"),
        raw_minus_shift_kept=("rawadj_opp", "mean"), predicted_from_published=("pubpred_opp", "mean"),
        shift_Rest=("s_Rest", "first"), shift_Stim48hr=("s_Stim48hr", "first")).reset_index()
    P.to_csv(REV / "alt_normalisation_raw_decomposition.per_regulator_37.csv", index=False)
    O.to_csv(REV / "alt_normalisation_raw_decomposition.offset_vs_shift.csv", index=False)

    C = E[E.kind == "rev"].copy()
    for st in STATES:
        C[f"s_{st}"] = s.reindex(C.regulator)[st].to_numpy()
    have = C[["s_Rest", "s_Stim48hr"]].notna().all(axis=1)
    C = C[have]
    C["abs_opp"] = opposite(C.lfc_Rest + C.s_Rest, C.lfc_Stim48 + C.s_Stim48hr)
    per_reg = C.groupby("regulator").agg(n=("abs_opp", "size"), kept=("abs_opp", "mean"))
    # regulator RNA shift = mean of |s| over the two states; quartiles over the 324 regulators
    per_reg = per_reg.join(s.abs().mean(axis=1).rename("abs_shift"))
    per_reg["quartile"] = pd.qcut(per_reg.abs_shift, 4, labels=["Q1", "Q2", "Q3", "Q4"])
    per_reg.rename(columns={"kept": "predicted_raw_kept"}).to_csv(
        REV / "alt_normalisation_raw_decomposition.census_per_regulator.csv")
    by_q = {}
    for q, d in per_reg.groupby("quartile", observed=True):
        by_q[str(q)] = {"regulators": int(len(d)), "reversals": int(d.n.sum()),
                        "abs_shift_range": [float(d.abs_shift.min()), float(d.abs_shift.max())],
                        "predicted_opposite": float(np.average(d.kept, weights=d.n))}
    out["census"] = {
        "n_reversals_with_shift": int(len(C)),
        "n_reversals_total": 4379,
        "predicted_opposite_in_absolute_counts": float(C.abs_opp.mean()),
        "n_predicted_opposite": int(C.abs_opp.sum()),
        "regulators_with_reversals": int(len(per_reg)),
        "by_regulator_shift_quartile": by_q,
    }

    dst = REV / "alt_normalisation_raw_decomposition.json"
    dst.write_text(json.dumps(out, indent=1, default=float))
    o = out["offset_vs_shift"]
    print(f"offset = {o['intercept']:+.3f} + {o['slope']:.3f} x shift  (r {o['r']:.3f}, n {o['n']}, "
          f"median |resid| {o['median_abs_residual']:.3f})")
    for w, v in out["shift_by_stratum"].items():
        print(f"  {w:9s} |shift| median {v['median_abs_shift']:.3f}  range {v['min_abs_shift']:.3f}-"
              f"{v['max_abs_shift']:.3f}")
    for w, v in out["edges"].items():
        print(f"{w:9s} n {v['n_rev']:4d}  CP10K {v['cp10k_opposite']:.3f}  RAW {v['raw_opposite']:.3f}  "
              f"RAW-shift {v['raw_minus_shift_opposite']:.3f}  predicted {v['predicted_raw_opposite']:.3f}  "
              f"per-edge match {v['prediction_matches_raw_per_edge']:.3f}")
    print("published-effect model on the 37:", out["published_model_validation"])
    print("census:", json.dumps(out["census"], indent=1, default=float))


if __name__ == "__main__":
    main()
