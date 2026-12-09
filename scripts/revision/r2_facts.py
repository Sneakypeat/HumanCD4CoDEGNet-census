#!/usr/bin/env python3
"""R2: small derived facts the R2 manuscript and response letter state, read from stored results only.

  holdout      the 7,995 matched reversal instances: unique regulator-target edges, edges seen in more
               than one of the six discovery directions; the six directions reuse four donors
  mixed_model  single-guide regulators, non-estimable fits, Poisson boundary, variance components at zero
               (and their guide-variance status for single-guide edges), endpoint-level support
  cbfb_il2ra   full-precision census values of the S3 anchor edge (Minor 7)
  housekeeping the alternative-normalisation pool: size, eligibility, stability, per-regulator exclusions

Writes data/revision/r2_facts.json
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
REV = ROOT / "data/revision"


def main() -> None:
    out: dict = {}
    # ---- donor-pair holdout: instances versus unique edges
    mp = pd.read_csv(REV / "holdout_attrition_matched_pairs.csv.gz")
    rv = mp[mp.kind == "rev"]
    assert len(rv) == 7995, len(rv)
    folds = rv.fold.nunique()
    donors = sorted({d for f in rv.fold for side in f.split("->") for d in side.split("_")})
    per_edge = rv.groupby(["regulator_id", "target_id"]).size()
    out["holdout"] = {"matched_reversal_instances": int(len(rv)), "directions": int(folds),
                      "donors_in_all_directions": len(donors),
                      "unique_edges": int(len(per_edge)), "edges_in_more_than_one_direction": int((per_edge > 1).sum()),
                      "max_directions_per_edge": int(per_edge.max()),
                      "unconditional_both_signs_rev": float(rv.both_match.mean()),
                      "unconditional_both_signs_stable": float(mp[mp.kind == "stable"].both_match.mean())}
    assert folds == 6 and len(donors) == 4
    # ---- mixed model diagnostics
    mm = pd.read_csv(REV / "interaction_mixed_model_edges.csv.gz")
    J = json.loads((REV / "interaction_mixed_model.json").read_text())
    r = mm[mm.kind == "rev"]
    one = r[r.n_guides == 1]
    out["mixed_model"] = {
        "model": J["model"], "batch_structure": J["batch_structure"], "glmmTMB_version": J["glmmTMB_version"],
        "reversals_tested": int(len(r)), "reversals_not_estimable": int((r.status != "ok").sum()),
        "reversals_poisson_boundary": int((r.family == "poisson").sum()),
        "reversals_all_four_variances_free": int(J["reversals"]["n_all_four_variances_free"]),
        "reversals_fitted_any_variance_at_zero": int(r[r.status == "ok"].at_zero.notna().sum()),
        "single_guide_reversals": int(len(one)),
        "single_guide_reversals_guide_variances_at_zero": int(one.at_zero.fillna("").str.contains("g0").sum()
                                                              if len(one) else 0),
        "single_guide_reversal_status": one.status.value_counts().to_dict(),
        "stable_tested": int((mm.kind == "stable").sum()),
        "stable_not_estimable": int(((mm.kind == "stable") & (mm.status != "ok")).sum()),
        "reversals_opposite_fitted_endpoints_both_p05": int(J["reversals"]["model_opposite_and_both_endpoints_p05"]),
        "stable_opposite_fitted_endpoints_both_p05": int(J["stable_matched"]["model_opposite_and_both_endpoints_p05"]),
        "reversals_interaction_q05_right_sign": int(J["reversals"]["q05_right_sign"]),
        "reversals_interaction_q05_t3": int(J["reversals"]["q05_t3_right_sign"])}
    # ---- CBFB-IL2RA precision
    c = pd.read_csv(ROOT / "data/census/census_master_edges.csv.gz")
    a = c[(c.regulator == "CBFB") & (c.target == "IL2RA")].iloc[0]
    out["cbfb_il2ra"] = {k: float(a[k]) for k in ("lfc_Rest", "se_Rest", "adjp_Rest", "lfc_Stim48", "se_Stim48",
                                                  "adjp_Stim48")}
    out["cbfb_il2ra"]["abs_lfc_Stim48_gt_0.5"] = bool(abs(a.lfc_Stim48) > 0.5)
    out["cbfb_il2ra"]["stim48_95ci"] = [float(a.lfc_Stim48 - 1.959964 * a.se_Stim48),
                                       float(a.lfc_Stim48 + 1.959964 * a.se_Stim48)]
    # ---- housekeeping pool
    H = json.loads((REV / "alt_normalisation.json").read_text())
    hk = H["housekeeping"]
    regs = pd.DataFrame(H["regulators"])
    out["housekeeping"] = {"eligible": hk["pool_eligible"], "pool": hk["pool_size"],
                           "max_abs_log2_stim_over_rest": hk["max_abs_log2_stim_over_rest"],
                           "per_regulator_min": hk["per_regulator_min"], "per_regulator_max": hk["per_regulator_max"],
                           "n_regulators": int(len(regs)), "groups": regs.why.value_counts().to_dict()}
    (REV / "r2_facts.json").write_text(json.dumps(out, indent=1, default=float))
    print(json.dumps(out, indent=1, default=float))


if __name__ == "__main__":
    main()
