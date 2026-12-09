#!/usr/bin/env python3
"""R2 Major 2: donor-specific knockdown effects at rest and 48 h for every mixed-model edge, and the S3 Table panel.

Input: the pseudobulks built for the mixed model (interaction_mixed_model_extract.py), one unit per
guide x donor x lane for each regulator and one non-targeting unit per donor x lane, with the edge list
(4,379 reversals and their matched stable edges).

Per edge (regulator r, target t), donor d and state s, on r's guide units u in (d, s):
  offset_u   = lib_u x (count of t + 0.5) / total UMI of the non-targeting unit of the same donor and lane,
               the control-rate offset of the mixed model (Supplementary Note 5.1)
  effect     = log2( sum_u y_u / sum_u offset_u )       (intercept-only Poisson GLM with offset; closed form)
  SE         = sqrt( phi / sum_u y_u + 1 / sum_lanes y_ctrl ) / ln 2
               phi = Pearson dispersion across the donor's guide units (floored at 1; 1 if one unit);
               the second term is the sampling error of the control rate
Not estimable when sum_u y_u = 0.

Summaries: per edge, the number of donors whose two estimates both carry the atlas endpoint signs; for
reversals against matched stable edges. These reuse the discovery data (the census pools the same four
donors), so they describe donor heterogeneity; they are not a held-out test.

Writes data/revision/r2_donor_specific_effects.csv.gz (edge x donor)
       data/revision/r2_donor_specific_effects.json
       data/revision/r2_donor_specific_s3.csv (the 12 S3 Table reversals)
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
MM = ROOT / "data/revision/interaction_mm"
REV = ROOT / "data/revision"
DONORS, STATES = ("D1", "D2", "D3", "D4"), ("Rest", "Stim48hr")
S3 = [("CBFB", "IL2RA"), ("STAT5B", "GNLY"), ("MED24", "LTA"), ("MED12", "CD68"), ("BATF", "AHR"),
      ("CCNC", "CCR5"), ("CCNC", "CCR1"), ("TADA2B", "CCR7"), ("TAF6L", "CCR7"), ("VAV1", "CCR5"),
      ("ZAP70", "CCR5"), ("PNPT1", "IL2")]
LN2 = np.log(2.0)


def one_state(donor: str, state: str, edges: pd.DataFrame) -> pd.DataFrame:
    U = pd.read_csv(MM / f"interaction_mm.{donor}_{state}.units.csv.gz")
    C = pd.read_csv(MM / f"interaction_mm.{donor}_{state}.counts.csv.gz")
    assert U.unit_id.is_unique and (U.donor == donor).all() and (U.state == state).all()
    ntc = U[U.regulator == "NTC"].set_index("lane")
    assert ntc.index.is_unique and len(ntc) >= 1
    ctrl = C[C.unit_id.isin(ntc.unit_id)].merge(U[["unit_id", "lane"]], on="unit_id")
    ctrl_count = ctrl.pivot_table(index="target_ensg", columns="lane", values="count", aggfunc="sum").fillna(0)
    ctrl_lib = ntc.lib
    g = U[U.regulator != "NTC"]
    counts = C[C.unit_id.isin(g.unit_id)].merge(g[["unit_id", "regulator", "guide", "lane", "lib", "n_cells"]],
                                                 on="unit_id")
    by_edge = {k: v.set_index("unit_id")["count"] for k, v in counts.groupby(["regulator", "target_ensg"])}
    by_reg = {k: v for k, v in g.groupby("regulator")}
    rows = []
    for (r, t), _ in edges.groupby(["regulator", "target_ensg"]):
        units = by_reg.get(r, g.iloc[0:0])
        if len(units) == 0:
            rows.append((r, t, donor, state, 0, 0, np.nan, np.nan, "no_units"))
            continue
        cc = ctrl_count.loc[t] if t in ctrl_count.index else pd.Series(0.0, index=ctrl_count.columns)
        y = by_edge.get((r, t), pd.Series(dtype=float))
        y = y.reindex(units.unit_id).fillna(0.0).to_numpy(float)      # absent row = zero count
        rate = ((cc.reindex(units.lane, fill_value=0.0).to_numpy(float) + 0.5)
                / ctrl_lib.reindex(units.lane).to_numpy(float))
        assert np.isfinite(rate).all() and (rate > 0).all(), (r, t, donor, state)
        off = units.lib.to_numpy(float) * rate
        if y.sum() == 0:
            rows.append((r, t, donor, state, len(units), int(units.n_cells.sum()), np.nan, np.nan, "zero_counts"))
            continue
        beta = np.log(y.sum() / off.sum())
        mu = off * np.exp(beta)
        phi = max(1.0, float(((y - mu) ** 2 / mu).sum() / (len(y) - 1))) if len(y) > 1 else 1.0
        ctrl_total = float(cc.reindex(units.lane.unique(), fill_value=0.0).sum()) + 0.5
        se = np.sqrt(phi / y.sum() + 1.0 / ctrl_total)
        rows.append((r, t, donor, state, len(units), int(units.n_cells.sum()), beta / LN2, se / LN2, "ok"))
    return pd.DataFrame(rows, columns=["regulator", "target_ensg", "donor", "state", "n_units", "n_cells",
                                       "lfc_log2", "se_log2", "status"])


def main() -> None:
    edges = pd.read_csv(MM / "interaction_mm.edges.csv")
    assert (edges.kind == "rev").sum() == 4379
    parts = [one_state(d, s, edges) for d in DONORS for s in STATES]
    D = pd.concat(parts, ignore_index=True)
    # one row per edge and donor, kept even when neither state is estimable (pivot_table would drop it)
    key = ["regulator", "target_ensg", "donor"]
    st = {s: D[D.state == s].drop(columns="state").rename(
        columns={"lfc_log2": f"lfc_log2_{s}", "se_log2": f"se_log2_{s}", "status": f"status_{s}",
                 "n_units": f"n_units_{s}", "n_cells": f"n_cells_{s}"}) for s in STATES}
    W = st["Rest"].merge(st["Stim48hr"], on=key, how="outer", validate="one_to_one")
    assert len(W) == edges[["regulator", "target_ensg"]].drop_duplicates().shape[0] * len(DONORS)
    W = W.merge(edges[["regulator", "target", "target_ensg", "kind", "match_id", "lfc_Rest", "lfc_Stim48"]],
                              on=["regulator", "target_ensg"], how="left", validate="many_to_one")
    est = W.lfc_log2_Rest.notna() & W.lfc_log2_Stim48hr.notna()
    W["both_signs_as_atlas"] = est & (np.sign(W.lfc_log2_Rest) == np.sign(W.lfc_Rest)) & \
        (np.sign(W.lfc_log2_Stim48hr) == np.sign(W.lfc_Stim48))
    W["estimable"] = est
    per = W.groupby(["regulator", "target_ensg", "kind"]).agg(
        donors_estimable=("estimable", "sum"), donors_both_signs=("both_signs_as_atlas", "sum")).reset_index()
    # sanity: the donor-mean effect must track the pooled census effect
    mean_eff = W[est].groupby(["regulator", "target_ensg"])[["lfc_log2_Rest", "lfc_log2_Stim48hr"]].mean()
    j = mean_eff.join(edges.set_index(["regulator", "target_ensg"])[["lfc_Rest", "lfc_Stim48"]])
    rho = {"rest": float(j[["lfc_log2_Rest", "lfc_Rest"]].corr(method="spearman").iloc[0, 1]),
           "stim48": float(j[["lfc_log2_Stim48hr", "lfc_Stim48"]].corr(method="spearman").iloc[0, 1])}
    assert rho["rest"] > 0.5 and rho["stim48"] > 0.5, rho
    out = {"_what": "donor-specific effects (control-rate offset, quasi-Poisson SE) for mixed-model edges",
           "_caution": "same donors as the census: descriptive donor heterogeneity, not held-out replication",
           "status_counts": D.status.value_counts().to_dict(),
           "spearman_donor_mean_vs_census": rho, "by_kind": {}}
    for k in ("rev", "stable"):
        p = per[per.kind == k]
        full = p[p.donors_estimable == 4]
        out["by_kind"][k] = {"edges": int(len(p)), "all_four_donors_estimable": int(len(full)),
                             "distribution_donors_both_signs_given_4": full.donors_both_signs.value_counts()
                             .sort_index().astype(int).to_dict(),
                             "share_ge3_of_4": float((full.donors_both_signs >= 3).mean()),
                             "share_4_of_4": float((full.donors_both_signs == 4).mean())}
    s3 = pd.DataFrame(S3, columns=["regulator", "target"])
    s3w = s3.merge(W, on=["regulator", "target"], how="left")
    assert s3w.donor.notna().all() and len(s3w) == 48
    s3w.to_csv(REV / "r2_donor_specific_s3.csv", index=False, float_format="%.4f")
    out["s3_panel"] = (s3w.groupby(["regulator", "target"], sort=False)
                       .agg(donors_estimable=("estimable", "sum"), donors_both_signs=("both_signs_as_atlas", "sum"))
                       .reset_index().to_dict("records"))
    W.to_csv(REV / "r2_donor_specific_effects.csv.gz", index=False, float_format="%.5g")
    (REV / "r2_donor_specific_effects.json").write_text(json.dumps(out, indent=1, default=int))
    print(json.dumps(out, indent=1, default=int))


if __name__ == "__main__":
    main()
