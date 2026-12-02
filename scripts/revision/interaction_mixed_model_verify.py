#!/usr/bin/env python3
"""B9 verification: recount the mixed-model headline independently of the R script that made it.

Reads data/revision/interaction_mixed_model_edges.csv.gz (written by
interaction_mixed_model_fit.R) and:
  1. re-derives BH q-values from the stored p-values in numpy and the count of reversals with an
     interaction at q < 0.05 in the census direction, and asserts both equal the R summary;
  2. re-derives the tested edge set from the census with the extractor's own selection function
     and asserts it equals the set the cluster used;
  3. compares the mixed-model interaction with the census interaction contrast
     (interaction_contrast_census.py), edge for edge.
Writes data/revision/interaction_mixed_model.verification.json
"""
from __future__ import annotations

import importlib.util
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[2]
REV = ROOT / "data/revision"


def bh(p: np.ndarray) -> np.ndarray:
    n = len(p)
    o = np.argsort(p)
    q = p[o] * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(n)
    out[o] = np.minimum(q, 1.0)
    return out


def main() -> None:
    R = pd.read_csv(REV / "interaction_mixed_model_edges.csv.gz")
    S = json.loads((REV / "interaction_mixed_model.json").read_text())
    assert len(R) == 8755 and int((R.kind == "rev").sum()) == 4379

    # 2. the tested edges are the ones the selection rule gives on the census
    spec = importlib.util.spec_from_file_location(
        "imm", ROOT / "scripts/revision/interaction_mixed_model_extract.py")
    imm = importlib.util.module_from_spec(spec); spec.loader.exec_module(imm)
    E = pd.read_csv(ROOT / "data/census/census_master_edges.csv.gz")
    E = E[~E.is_self.astype(bool)]
    assert len(E) == 83489 and int((E.kind == "rev").sum()) == 4379
    T = imm.select_edges(E)
    key = ["regulator", "target_ensg", "kind", "match_id"]
    assert T[key].reset_index(drop=True).equals(R[key].reset_index(drop=True)), "edge set differs"

    # 1. independent recount
    ok = R.status == "ok"
    q = np.full(len(R), np.nan)
    q[ok.to_numpy()] = bh(R.loc[ok, "p_inter"].to_numpy())
    assert np.allclose(q[ok], R.loc[ok, "q_inter"], rtol=1e-9, atol=1e-12)
    right = np.sign(R.inter) == np.sign(R.lfc_Stim48 - R.lfc_Rest)
    out = {"_what": "independent recount of the B9 mixed-model headline", "by_kind": {}}
    for kind in ("rev", "stable"):
        m = (R.kind == kind).to_numpy()
        n_pass = int((m & ok & (q < 0.05) & right).sum())
        key_s = "reversals" if kind == "rev" else "stable_matched"
        assert n_pass == S[key_s]["q05_right_sign"], (kind, n_pass, S[key_s]["q05_right_sign"])
        out["by_kind"][kind] = {"n": int(m.sum()), "estimable": int((m & ok).sum()),
                                "q05_right_sign": n_pass,
                                "q05_right_sign_pct_of_tested": 100 * n_pass / int(m.sum())}

    # 3. agreement with the census interaction contrast (published per-state DESeq2 effects)
    X = pd.read_csv(REV / "interaction_contrast_edges.csv.gz",
                    usecols=["regulator", "target", "kind", "delta", "delta_z", "delta_q"])
    M = R.merge(X, on=["regulator", "target", "kind"], how="left", validate="one_to_one")
    assert M.delta.notna().all(), "an edge has no census contrast"
    o = M[M.status == "ok"]
    rv = o[o.kind == "rev"]
    out["vs_census_contrast"] = {
        "spearman_interaction_all": float(stats.spearmanr(o.inter, o.delta).statistic),
        "spearman_z_all": float(stats.spearmanr(o.z_inter, o.delta_z).statistic),
        "sign_agreement_reversals": float((np.sign(rv.inter) == np.sign(rv.delta)).mean()),
        "reversals_census_q05": int((rv.delta_q < 0.05).sum()),
        "reversals_both_q05_same_sign": int(((rv.delta_q < 0.05) & (rv.q_inter < 0.05) &
                                             (np.sign(rv.inter) == np.sign(rv.delta))).sum()),
        "median_ratio_se_mixed_over_census": float(np.median(
            o.inter_se / (o.delta / o.delta_z).abs())),
    }
    # 4. descriptive context for the write-up, from the same table
    R["q"] = q
    R["pass"] = ok & (R.q < 0.05) & right
    R["weaker"] = np.minimum(R.lfc_Rest.abs(), R.lfc_Stim48.abs())
    rv = R[R.kind == "rev"]
    out["reversals_by_min_endpoint_magnitude"] = {
        f">{t}": {"n": int((rv.weaker > t).sum()), "pass": int(rv.loc[rv.weaker > t, "pass"].sum())}
        for t in (0.0, 0.25, 0.5, 1.0)}
    est = R[ok]
    out["design"] = {
        "guides_per_regulator": {str(k): int(v) for k, v in
                                 est.groupby("regulator").n_guides.max().value_counts().sort_index().items()},
        "edges_with_all_four_donors": int((est.n_donors == 4).sum()),
        "median_cells_per_edge": float(est.n_cells.median()),
        "median_units_per_edge": float(est.n_units.median()),
    }
    # the most conservative reference, t with 3 df (four donors), unadjusted and BH
    out["t3_reference"] = {kind: {
        "nominal_p05_right_sign": int(((est.kind == kind) & (est.p_inter_t3 < 0.05) &
                                       right[ok]).sum()),
        "bh_q05_right_sign": int(((est.kind == kind) & (est.q_inter_t3 < 0.05) & right[ok]).sum()),
        "min_p_t3": float(est.loc[est.kind == kind, "p_inter_t3"].min())}
        for kind in ("rev", "stable")}
    (REV / "interaction_mixed_model.verification.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
