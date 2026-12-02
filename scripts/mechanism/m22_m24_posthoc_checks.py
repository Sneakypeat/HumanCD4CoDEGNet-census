#!/usr/bin/env python3
"""POST-HOC, descriptive robustness checks on M23 and M24 (not pre-specified; no decision rests on
them). Written after the sealed results to stop over-reading two positive outcomes.

M23  (a) P1/P2 without CCNC and without the five regulators with most reversals;
     (b) is the model reversal-specific? Accuracy of predicted Rest and Stim48hr signs for reversal
         versus stable edges. If Rest-sign accuracy is the same for both, P2 mostly reflects
         predicting each edge's Rest sign, and P1 carries the reversal-specific evidence.
M24  (c) the same promoter and burst contrasts for all OTHER census regulators, to ask whether the
         co-activator result is co-activator-specific or a property of reversal targets in general.

Writes data/mechanism/m22_m24_posthoc_checks.json
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT / "scripts"), str(ROOT / "scripts/analysis")]
sys.path.insert(0, str(ROOT / "scripts/mechanism"))
from arce_protein_rna_concordance import ZHU, categorical  # noqa: E402
from m23_timing_model import CENSUS, FEATURES, SLOPE, STATES, Displacement, stats  # noqa: E402
from m24_coactivator_promoter import COACT, mh_or  # noqa: E402

OUT = ROOT / "data/mechanism/m22_m24_posthoc_checks.json"


def main() -> None:
    feats = pd.read_csv(FEATURES, sep="\t").set_index("ensg")
    e = pd.read_csv(CENSUS, usecols=["regulator", "regulator_ensg", "target_ensg", "is_self", "kind",
                                     "direction", "lfc_Rest", "lfc_Stim48", "baseMean_Rest"])
    e = e[~e["is_self"]].copy()
    regs = sorted(e["regulator_ensg"].unique())
    with h5py.File(ZHU, "r") as f:
        var = categorical(f["var"], "gene_ids").astype(str)
        tc = categorical(f["obs"], "target_contrast").astype(str)
        cond = categorical(f["obs"], "culture_condition").astype(str)
        row = {(t, c): i for i, (t, c) in enumerate(zip(tc, cond))}
        genes = np.array([g for g in var if g in feats.index])
        cols = np.array([i for i, g in enumerate(var) if g in feats.index])
        data = {}
        for s in STATES:
            idx = np.array([row[(r, s)] for r in regs]); order = np.argsort(idx); inv = np.argsort(order)
            data[s] = {k: f[f"layers/{k}"][idx[order], :][inv][:, cols] for k in ("log_fc", "lfcSE", "baseMean")}
    gpos = {g: k for k, g in enumerate(genes)}; rpos = {r: k for k, r in enumerate(regs)}
    q = {s: pd.qcut(np.log1p(np.nanmedian(data[s]["baseMean"], axis=0)), 5, labels=False).astype(int) for s in STATES}
    strata = q["Rest"] * 5 + q["Stim48hr"]
    excl = np.zeros((len(regs), len(genes)), bool)
    for r, t in zip(e["regulator_ensg"], e["target_ensg"]):
        if t in gpos: excl[rpos[r], gpos[t]] = True
    for r in regs:
        if r in gpos: excl[rpos[r], gpos[r]] = True
    tau = {}
    for s in STATES:
        Y, SE = data[s]["log_fc"], data[s]["lfcSE"]
        ok = np.isfinite(Y) & np.isfinite(SE) & (SE > 0) & ~excl
        W = np.where(ok, 1.0 / np.where(ok, SE, 1.0) ** 2, 0.0)
        tau[s] = Displacement(np.where(ok, Y, 0.0), W, strata).fit(feats.loc[genes, SLOPE[s]].to_numpy())
    sc = e[e["target_ensg"].isin(gpos)].copy()
    sc["tr"] = sc["regulator_ensg"].map(lambda r: tau["Rest"][rpos[r]])
    sc["t8"] = sc["regulator_ensg"].map(lambda r: tau["Stim48hr"][rpos[r]])
    sc = sc[np.isfinite(sc["tr"]) & np.isfinite(sc["t8"])]
    sc["pr"] = sc["tr"] * feats.loc[sc["target_ensg"], SLOPE["Rest"]].to_numpy()
    sc["p8"] = sc["t8"] * feats.loc[sc["target_ensg"], SLOPE["Stim48hr"]].to_numpy()
    sc["rev"] = sc["kind"].eq("rev"); sc["gained"] = sc["direction"].eq("gained_on_activation")

    def p12(d):
        return stats(d["pr"].to_numpy(), d["p8"].to_numpy(), d["rev"].to_numpy(), d["gained"].to_numpy())
    top5 = e[e["kind"].eq("rev")]["regulator"].value_counts().index[:5].tolist()
    out = {"_what": "POST-HOC descriptive checks; not pre-specified; no decision rests on them"}
    out["m23_all"] = dict(zip(("P1", "P2"), p12(sc)))
    out["m23_without_CCNC"] = dict(zip(("P1", "P2"), p12(sc[sc["regulator"] != "CCNC"])))
    out["m23_without_top5"] = {"dropped": top5, **dict(zip(("P1", "P2"), p12(sc[~sc["regulator"].isin(top5)])))}
    acc = {}
    for lab, m in (("reversal", sc["rev"]), ("stable", ~sc["rev"])):
        d = sc[m]
        acc[lab] = {"n": int(len(d)),
                    "rest_sign_accuracy": float((np.sign(d["pr"]) == np.sign(d["lfc_Rest"])).mean()),
                    "stim48_sign_accuracy": float((np.sign(d["p8"]) == np.sign(d["lfc_Stim48"])).mean()),
                    "both_signs_accuracy": float(((np.sign(d["pr"]) == np.sign(d["lfc_Rest"]))
                                                  & (np.sign(d["p8"]) == np.sign(d["lfc_Stim48"]))).mean())}
    out["m23_sign_accuracy_by_edge_kind"] = acc

    prom = pd.read_csv(ROOT / "data/mechanism/m24_target_promoter_features.tsv", sep="\t")
    d = e.merge(prom, left_on="target_ensg", right_on="ensg", how="inner")
    d["rev"] = d["kind"].eq("rev")
    res = {}
    for lab, m in (("coactivators", d["regulator"].isin(COACT)), ("all_other_regulators", ~d["regulator"].isin(COACT))):
        x = d[m].copy()
        x["q"] = pd.qcut(x["baseMean_Rest"].rank(method="first"), 4, labels=False)
        st = (x["regulator"] + "_" + x["q"].astype(str)).to_numpy()
        rv = x["rev"].to_numpy(bool)
        res[lab] = {"edges": int(len(x)), "reversals": int(rv.sum()),
                    "TATA_or": mh_or(rv, x["has_TATA"].to_numpy(bool), st),
                    "no_CGI_or": mh_or(rv, ~x["has_CGI"].to_numpy(bool), st),
                    "burst_diff": float(x.loc[rv, "burst"].mean() - x.loc[~rv, "burst"].mean()),
                    "pct_no_CGI_rev_vs_stable": [float(100 * (~x.loc[rv, "has_CGI"]).mean()),
                                                 float(100 * (~x.loc[~rv, "has_CGI"]).mean())]}
    out["m24_coactivators_vs_all_other_regulators"] = res
    OUT.write_text(json.dumps(out, indent=1, default=float))
    print(json.dumps(out, indent=1, default=float))


if __name__ == "__main__":
    main()
