#!/usr/bin/env python3
"""Activation-axis Methods facts for R2.3: panel construction, census overlap, sign-change threshold.

Reviewer 2 asks how the 5,793-gene activation panel was built, whether it overlaps the census
targets (circularity), and how the "edge-specific sign-change thresholds" were defined.

Inputs (all in the repo):
  data/revision/activation_state_panel_5793.txt   the panel, copied unchanged from the
      cluster (work/atlas_state_panel.txt, written by gate job 395235 on 2026-07-17)
  data/revision/activation_state_panel_gate.json  that job's gate report ($HOME-sanitised)
  data/revision/activation_score_model.npz         the leave-one-donor-out score model
      (fit job 395246) whose tertile cuts define the K = 3 activation sub-states in the
      sufficient statistics used by the composition analysis and by A2
  data/census/census_master_edges.csv.gz            the current census
  data/atlas/atlas_edge_composition_v2_identity_safe.csv.gz  the published composition
      table (builder sha256 1c36c235...; 4,102 scored reversals)
  data/revision/atlas_var_gene_names.tsv            raw atlas var (atlas_var_gene_names.py),
      symbols for the marker genes only
Output: data/revision/activation_panel_overlap.json
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
REV = ROOT / "data/revision"
PANEL_MD5 = "c44466a55018a00f30661ee39beabe34"          # cluster work/atlas_state_panel.txt
MODEL_MD5 = "de5bbbb44f00b8232aa6ea20f5c5ff04"          # cluster work/atlas_score_model.npz
COMP_SHA = "6c7920b60ca3052a92809c0af29370270269590642e5433886d2590b01ddda55"


def digest(path: Path, algo: str) -> str:
    return hashlib.new(algo, path.read_bytes()).hexdigest()


def main() -> None:
    panel_path = REV / "activation_state_panel_5793.txt"
    assert digest(panel_path, "md5") == PANEL_MD5, "panel copy differs from the cluster file"
    panel = panel_path.read_text().split()
    assert len(panel) == 5793 and len(set(panel)) == 5793 and all(g.startswith("ENSG") for g in panel)
    P = set(panel)

    gate = json.loads((REV / "activation_state_panel_gate.json").read_text())
    assert gate["passed"] is True and gate["exclusion"]["n_candidate_pre_expression_filter"] == 5793
    # 2026-11-24 rerun of the same builder on the restored raw atlas (activation_panel_rerun.sbatch,
    # job 3116827): its panel file had md5 c44466a5..., byte-identical to the July panel
    rerun = json.loads((REV / "activation_panel_rerun_gate.json").read_text())
    for k in ("census", "perturbed", "exclusion", "expression_audit", "separation"):
        assert rerun[k] == gate[k], f"rerun differs from July gate in {k}"
    assert rerun["markers"]["n_markers_on_fit_half"] == gate["markers"]["n_markers_on_fit_half"]

    model_path = REV / "activation_score_model.npz"
    assert digest(model_path, "md5") == MODEL_MD5
    m = np.load(model_path, allow_pickle=False)
    assert list(m["panel_genes"]) == panel, "score model was fitted on a different panel order"
    keys = [str(k) for k in m["keys"]]
    marker_sets = {k: set(np.asarray(panel)[m["marker"][i]]) for i, k in enumerate(keys)}
    markers = set().union(*marker_sets.values())

    E = pd.read_csv(ROOT / "data/census/census_master_edges.csv.gz",
                    usecols=["regulator_ensg", "target_ensg", "is_self", "kind"])
    E = E[~E.is_self.astype(bool)]
    assert len(E) == 83489 and int((E.kind == "rev").sum()) == 4379
    T_all = set(E.target_ensg)
    T_rev = set(E.loc[E.kind == "rev", "target_ensg"])
    R = set(E.regulator_ensg)
    assert len(T_rev) == 2577, len(T_rev)

    names = pd.read_csv(REV / "atlas_var_gene_names.tsv", sep="\t")   # atlas_var_gene_names.py
    assert len(names) == 18130 and P <= set(names.gene_id)
    sym = dict(zip(names.gene_id, names.gene_name))

    out: dict = {"_what": "R2.3 activation-axis Methods facts: panel, overlap, sign-change threshold"}
    out["panel"] = {
        "n_genes": len(panel), "md5": PANEL_MD5,
        "built_by": "cluster scripts/atlas_state_panel.py, gate job 395235, 2026-07-17",
        "reproduced": "2026-11-24, job 3116827, same builder (md5 e1f49238) and July census on the "
                      "restored raw atlas: byte-identical panel, identical gate numbers",
        "construction": {
            "start": "all 18,130 genes in the raw atlas var space",
            "excluded_census_union": gate["exclusion"]["n_census_union"],
            "census_used_for_exclusion": gate["census"],
            "excluded_perturbed_union": gate["exclusion"]["n_perturbed_all_union"],
            "excluded_mitochondrial": gate["exclusion"]["n_mt"],
            "excluded_puror_transgene": gate["exclusion"]["puror_excluded"],
            "n_excluded_total": gate["exclusion"]["n_excluded_total"],
            "expression_filter_on_panel": "none; expression is required of markers inside the score",
            "split_half_cliffs_delta": gate["separation"]["CROSS_FITTED_cliffs_delta_stim_vs_rest"],
        },
    }
    out["overlap_with_current_census"] = {
        "census_targets": len(T_all), "panel_in_census_targets": len(P & T_all),
        "reversal_targets": len(T_rev), "panel_in_reversal_targets": len(P & T_rev),
        "census_regulators": len(R), "panel_in_census_regulators": len(P & R),
    }
    out["score_markers"] = {
        "rule": "fold-specific: |mean log1p(CP10K) Stim48hr - Rest| >= 0.15 and training mean >= 0.05 "
                "in non-targeting cells of the three training donors",
        "n_per_fit": {k: len(v) for k, v in marker_sets.items()},
        "n_union": len(markers),
        "union": sorted(f"{sym.get(g, '?')} ({g})" for g in markers),
        "markers_in_census_targets": len(markers & T_all),
        "markers_in_reversal_targets": len(markers & T_rev),
        "markers_in_census_regulators": len(markers & R),
        "tertile_cuts_per_held_out_donor_state": {k: [float(c) for c in m["cuts"][i]]
                                                  for i, k in enumerate(keys)},
    }

    comp_path = ROOT / "data/atlas/atlas_edge_composition_v2_identity_safe.csv.gz"
    assert digest(comp_path, "sha256") == COMP_SHA
    C = pd.read_csv(comp_path)
    rv = C[C.kind == "rev"]
    assert len(rv) == 4102 and rv.comp_real.notna().all()
    ratio = rv.comp_real / rv.minmag
    pub = json.loads((ROOT / "data/atlas/atlas_composition_FINAL.json").read_text())
    med_ratio = float(rv.minmag.median() / rv.comp_real.median())
    assert abs(med_ratio - pub["composition_x_below_endpoint"]) < 1e-9
    assert int((rv.comp_real > rv.minmag).sum()) == pub["n_that_could_flip"] == 0
    out["sign_change_threshold"] = {
        "definition": "for each edge, the magnitude of its weaker endpoint, min(|log2FC Rest|, "
                      "|log2FC Stim48hr|); composition is evaluated at that same (binding) endpoint",
        "composition_statistic": "mean over donor-guide units (>= 10 cells in every sub-state) of the "
                                 "absolute Shapley between-sub-state component, K = 3",
        "n_reversals_scored": int(len(rv)),
        "median_weaker_endpoint": float(rv.minmag.median()),
        "median_composition": float(rv.comp_real.median()),
        "median_ratio_endpoint_over_composition": med_ratio,
        "n_composition_exceeds_threshold": 0,
        "composition_over_threshold_max": float(ratio.max()),
        "composition_over_threshold_q99": float(ratio.quantile(0.99)),
        "n_composition_over_half_threshold": int((ratio > 0.5).sum()),
    }
    dst = REV / "activation_panel_overlap.json"
    dst.write_text(json.dumps(out, indent=1))
    print(json.dumps({k: v for k, v in out.items() if k != "score_markers"}, indent=1))
    print("markers:", out["score_markers"]["n_per_fit"], "union", len(markers),
          "in census targets", len(markers & T_all), "in regulators", len(markers & R))
    print(", ".join(out["score_markers"]["union"]))


if __name__ == "__main__":
    main()
