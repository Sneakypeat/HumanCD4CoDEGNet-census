#!/usr/bin/env python3
"""B1(ii): attrition table for the single-cell detection/intensity decomposition (R3.7).

The decomposition (Figure 4, v5.1 production bundle) reports components for 1,899 of the
4,379 census reversals. This script makes the selection visible: it re-derives the
4,379 -> 3,000 -> 1,910 -> 1,899 waterfall from the sealed bundle, then compares the
retained reversals with each excluded class on magnitude, pseudobulk expression, interaction
strength, orientation, donor support and target detection.

The bundle is loaded through fig4_production_v5_1.load_production_bundle, so every sealed
artefact passes its SHA-256 and custody checks before a number is read. No estimate is
recomputed; the script only joins and summarises.

Detection is available only where the single-cell extraction ran (the 3,000 edges with
metadata support): case detection = share of perturbed cells with target UMI > 0 (both
guides, all units), reference detection = the frozen p_ref of estimated units.

Output: data/revision/decomposition_attrition.json, decomposition_attrition_table.tsv,
        decomposition_attrition_edges.csv.gz
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts/response_shape"))
sys.path[:0] = [str(ROOT / "scripts"), str(ROOT / "scripts/analysis")]
import fig4_production_v5_1 as P  # noqa: E402  frozen, hash-pinned builder

OUT = ROOT / "data/revision"
GROUPS = {
    "ESTIMATED_CONTINUOUS_COMPONENTS": "retained",
    "UNANALYSABLE_METADATA_SUPPORT": "excluded: fewer than 3 donors with cells in both states",
    "UNANALYSABLE_POSITIVE_INTENSITY": "excluded: too few target-positive perturbed cells",
    "MIXED_OR_UNRESOLVED": "excluded: raw UMI-rate check disagrees",
}


def summarise(d: pd.DataFrame) -> dict:
    def med(c):
        v = d[c].dropna()
        return [round(float(v.median()), 4), int(len(v))] if len(v) else [None, 0]
    return {
        "n": int(len(d)), "regulators": int(d.regulator.nunique()), "targets": int(d.target.nunique()),
        "median_min_abs_log2fc": med("minmag"),
        "median_abs_log2fc_rest": med("abs_rest"), "median_abs_log2fc_48h": med("abs_stim"),
        "median_baseMean_geo": med("basemean_geo"),
        "median_abs_interaction_z": med("abs_delta_z"),
        "share_gained_on_activation": round(float((d.direction == "gained_on_activation").mean()), 4),
        "share_min_abs_log2fc_gt_0.5": round(float((d.minmag > 0.5).mean()), 4),
        "share_min_abs_log2fc_gt_1.0": round(float((d.minmag > 1.0).mean()), 4),
        "median_paired_donors": float(d.paired_donors.median()),
        "median_case_detection": med("case_detection"),
        "median_reference_detection": med("ref_detection"),
        "top5_regulator_share": round(float(d.regulator.value_counts().head(5).sum() / len(d)), 4) if len(d) else None,
    }


def main() -> None:
    bundle = P.load_production_bundle()          # runs the full sealed-artefact validation chain
    C = bundle.census.copy()
    assert len(C) == 4379 and C.reversal_edge_id.is_unique
    wf = bundle.waterfall.set_index("analysis_status")["edges"].to_dict()
    counts = C.analysis_status.value_counts().to_dict()
    assert counts == {k: int(v) for k, v in wf.items()}, (counts, wf)
    assert (int(C.metadata_eligible.sum()), counts["ESTIMATED_CONTINUOUS_COMPONENTS"]) == (3000, 1899)
    assert int(C.summary_status.eq("ESTIMATED_CONTINUOUS_COMPONENTS").sum()) == 1910
    # metadata support is exactly "regulator has cells in both states in >= 3 donors"
    assert (C.metadata_eligible == (C.paired_donors >= 3)).all()

    E = pd.read_csv(ROOT / "data/census/census_master_edges.csv.gz")
    E = E[~E.is_self.astype(bool)]
    assert len(E) == 83489 and int((E.kind == "rev").sum()) == 4379
    R = E[E.kind == "rev"].copy()
    R["minmag"] = np.minimum(R.lfc_Rest.abs(), R.lfc_Stim48.abs())
    R["abs_rest"], R["abs_stim"] = R.lfc_Rest.abs(), R.lfc_Stim48.abs()
    R["basemean_geo"] = np.sqrt(R.baseMean_Rest.clip(lower=0) * R.baseMean_Stim48hr.clip(lower=0))
    I = pd.read_csv(ROOT / "data/revision/interaction_contrast_edges.csv.gz")
    I = I[I.kind == "rev"][["regulator", "target", "delta_z"]]
    assert len(I) == 4379 and not I.duplicated(["regulator", "target"]).any()
    R = R.merge(I, on=["regulator", "target"], how="left", validate="one_to_one")
    assert R.delta_z.notna().all()
    R["abs_delta_z"] = R.delta_z.abs()

    D = C[["regulator_ensg", "target_ensg", "direction", "paired_donors", "analysis_status",
           "reversal_edge_id"]].merge(
        R[["regulator", "target", "regulator_ensg", "target_ensg", "minmag", "abs_rest", "abs_stim",
           "basemean_geo", "abs_delta_z"]],
        on=["regulator_ensg", "target_ensg"], how="left", validate="one_to_one")
    assert len(D) == 4379 and D.minmag.notna().all(), "census and v5.1 reversal identities disagree"

    U = bundle.unit_effects
    U = U[U.analysis_role.eq("REVERSAL")]
    cells = U.guide_A_n_cells + U.guide_B_n_cells
    det = U.guide_A_n_detected + U.guide_B_n_detected
    case = (det.groupby(U.parent_reversal_edge_id).sum() / cells.groupby(U.parent_reversal_edge_id).sum())
    ref = U[U.unit_status.eq("ESTIMATED_CONTINUOUS_COMPONENTS")].groupby("parent_reversal_edge_id").p_ref.mean()
    D["case_detection"] = D.reversal_edge_id.map(case)
    D["ref_detection"] = D.reversal_edge_id.map(ref)
    assert D.case_detection.notna().sum() == 3000, D.case_detection.notna().sum()
    D["group"] = D.analysis_status.map(GROUPS)
    assert D.group.notna().all()

    out: dict = {"_what": "B1(ii) attrition of the single-cell decomposition subset (R3.7)",
                 "waterfall": {"census_reversals": 4379, "metadata_support_3plus_donors": 3000,
                               "continuous_components_estimated": 1910,
                               "raw_rate_compatible_retained": 1899},
                 "groups": {}}
    out["groups"]["retained"] = summarise(D[D.group == "retained"])
    out["groups"]["all excluded"] = summarise(D[D.group != "retained"])
    for g in list(GROUPS.values())[1:]:
        out["groups"][g] = summarise(D[D.group == g])

    ret, exc = D[D.group == "retained"], D[D.group != "retained"]
    tests = {}
    for c in ("minmag", "abs_rest", "abs_stim", "basemean_geo", "abs_delta_z"):
        a, b = ret[c].dropna(), exc[c].dropna()
        u = stats.mannwhitneyu(a, b)
        tests[c] = {"retained_median": float(a.median()), "excluded_median": float(b.median()),
                    "n_retained": int(len(a)), "n_excluded": int(len(b)),
                    "common_language_effect": round(float(u.statistic / (len(a) * len(b))), 4),
                    "mannwhitney_p": float(u.pvalue)}
    # detection: only the positive-intensity class has a measured comparator
    pi = D[D.analysis_status == "UNANALYSABLE_POSITIVE_INTENSITY"]
    u = stats.mannwhitneyu(ret.case_detection, pi.case_detection)
    tests["case_detection_vs_positive_intensity_excluded"] = {
        "retained_median": float(ret.case_detection.median()), "excluded_median": float(pi.case_detection.median()),
        "common_language_effect": round(float(u.statistic / (len(ret) * len(pi))), 4), "mannwhitney_p": float(u.pvalue)}
    tab = pd.crosstab(D.group == "retained", D.direction)
    tests["direction_chi2_p"] = float(stats.chi2_contingency(tab)[1])
    out["retained_vs_excluded_tests"] = tests

    # retention by magnitude stratum, which links to the high-magnitude core (532 and 100)
    out["retention_by_min_abs_log2fc"] = {}
    for lab, lo, hi in (("<=0.25", 0, 0.25), ("0.25-0.5", 0.25, 0.5), ("0.5-1.0", 0.5, 1.0), (">1.0", 1.0, np.inf)):
        s = D[(D.minmag > lo) & (D.minmag <= hi)]
        out["retention_by_min_abs_log2fc"][lab] = {"n": int(len(s)), "retained": int((s.group == "retained").sum()),
                                                   "share": round(float((s.group == "retained").mean()), 4)}
    for thr, expect in ((0.5, 532), (1.0, 100)):
        s = D[D.minmag > thr]
        assert len(s) == expect, (thr, len(s))
        out["retention_by_min_abs_log2fc"][f"core >{thr}"] = {
            "n": int(len(s)), "retained": int((s.group == "retained").sum()),
            "share": round(float((s.group == "retained").mean()), 4)}

    # regulator view: is retention concentrated in a few regulators?
    per = D.groupby("regulator").agg(n=("group", "size"), kept=("group", lambda x: (x == "retained").sum()))
    out["regulators"] = {"with_reversals": int(len(per)), "with_any_retained": int((per.kept > 0).sum()),
                         "with_none_retained": int((per.kept == 0).sum()),
                         "reversals_in_regulators_with_none_retained": int(per.loc[per.kept == 0, "n"].sum())}

    rows = []
    for g, v in out["groups"].items():
        rows.append({"group": g, "n": v["n"], "regulators": v["regulators"],
                     "median_min_abs_log2FC": v["median_min_abs_log2fc"][0],
                     "median_abs_log2FC_rest": v["median_abs_log2fc_rest"][0],
                     "median_abs_log2FC_48h": v["median_abs_log2fc_48h"][0],
                     "median_baseMean": v["median_baseMean_geo"][0],
                     "median_abs_interaction_z": v["median_abs_interaction_z"][0],
                     "share_gained": v["share_gained_on_activation"],
                     "share_core_gt_0.5": v["share_min_abs_log2fc_gt_0.5"],
                     "median_case_detection": v["median_case_detection"][0],
                     "median_reference_detection": v["median_reference_detection"][0],
                     "top5_regulator_share": v["top5_regulator_share"]})
    pd.DataFrame(rows).to_csv(OUT / "decomposition_attrition_table.tsv", sep="\t", index=False)
    D.to_csv(OUT / "decomposition_attrition_edges.csv.gz", index=False)
    (OUT / "decomposition_attrition.json").write_text(json.dumps(out, indent=1, default=float))
    print(pd.DataFrame(rows).to_string(index=False))
    print(json.dumps({k: out[k] for k in ("retained_vs_excluded_tests", "retention_by_min_abs_log2fc", "regulators")},
                     indent=1, default=float))


if __name__ == "__main__":
    main()
