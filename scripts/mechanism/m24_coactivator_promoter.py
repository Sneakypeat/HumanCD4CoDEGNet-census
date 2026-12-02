#!/usr/bin/env python3
"""M24: co-activator promoter logic, as pre-specified in PRESPEC_mechanism_M22_M24.md.

Within CCNC and the six SAGA subunits with >= 100 reversals, do reversal edges point to targets of
a different core-promoter class or induction behaviour than the same regulator's stable edges?
  TATA      EPD 006 'TATA-box' flag of the gene's representative promoter (_1)
  no_CGI    no UCSC hg38 cpgIslandExt island overlapping TSS +/- 1 kb of that promoter
  burst     max over 2-48 h of GSE140244 donor-median log2 CPM change from 0 h (frozen 0a)
Primary: MH OR (TATA, no_CGI) and mean difference (burst), reversal vs stable edges, strata =
regulator x target baseMean_Rest quartile; two-sided permutation p (reversal labels shuffled within
strata, B = 10,000); Holm across the three. Sensitivity: strata x |0->48 h change| tertile.
Descriptive: frozen 910 / 631 targets (asserted), lost vs gained.

Writes data/mechanism/m24_coactivator_promoter.json and m24_target_promoter_features.tsv
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
CODEG = ROOT.parent
PRESPEC = ROOT / "docs/prereg/PRESPEC_mechanism_M22_M24.md"
SEAL = ROOT / "docs/prereg/PRESPEC_mechanism_M22_M24.sha256"
CENSUS = ROOT / "data/census/census_master_edges.csv.gz"
FEATURES = ROOT / "data/mechanism/gse140244_trajectory_features.tsv"
EPD = CODEG / "data/external/epd_006"
CGI = CODEG / "data/external/ucsc_hg38/cpgIslandExt.txt.gz"
OUT = ROOT / "data/mechanism/m24_coactivator_promoter.json"
OUT_FEAT = ROOT / "data/mechanism/m24_target_promoter_features.tsv"
COACT = ["CCNC", "TADA2B", "SGF29", "SUPT7L", "TAF6L", "SUPT20H", "TADA1"]
SAGA = COACT[1:]
SEED, B_PERM = 20261024, 10000
TIMES = (2, 4, 8, 12, 24, 48)


def check_seal() -> str:
    got = hashlib.sha256(PRESPEC.read_bytes()).hexdigest()
    if got != SEAL.read_text().split()[0]:
        raise SystemExit("PRESPEC_mechanism_M22_M24.md changed after sealing")
    return got


def chrom_of(acc: str) -> str | None:
    if not acc.startswith("NC_0000"):
        return None
    n = int(acc.split(".")[0][-2:])
    return {23: "chrX", 24: "chrY"}.get(n, f"chr{n}") if 1 <= n <= 24 else None


def promoter_features() -> pd.DataFrame:
    mot = pd.read_csv(EPD / "promoter_motifs.txt", sep="\t").rename(columns={"#Name": "name"})
    ens = pd.read_csv(EPD / "promoter_ensembl.txt", sep="\t", header=None, names=["name", "ensg"])
    crd = pd.read_csv(EPD / "promoter_coordinate.txt", sep="\t", header=None,
                      names=["name", "acc", "tss", "strand", "org", "type"])
    p = mot.merge(ens, on="name").merge(crd[["name", "acc", "tss"]], on="name")
    p = p[p["name"].str.endswith("_1")].copy()            # representative promoter per gene
    p["chrom"] = p["acc"].map(chrom_of)
    p = p.dropna(subset=["chrom"]).drop_duplicates("ensg")
    cgi = pd.read_csv(CGI, sep="\t", header=None, usecols=[1, 2, 3], names=["chrom", "start", "end"])
    has = np.zeros(len(p), bool)
    for c, sub in p.groupby("chrom"):
        isl = cgi[cgi["chrom"] == c].sort_values("start")
        st, en = isl["start"].to_numpy(), isl["end"].to_numpy()
        lo, hi = sub["tss"].to_numpy() - 1000, sub["tss"].to_numpy() + 1000
        # an island overlaps [lo, hi] if start < hi and end > lo; islands do not overlap each other
        k = np.searchsorted(st, hi, side="left") - 1
        ok = (k >= 0) & (en[np.clip(k, 0, None)] > lo)
        has[p.index.get_indexer(sub.index)] = ok
    p["has_CGI"] = has
    return p[["ensg", "TATA-box", "has_CGI"]].rename(columns={"TATA-box": "has_TATA"})


def mh_or(rev, x, strata):
    num = den = 0.0
    for s in np.unique(strata):
        m = strata == s; n = m.sum(); r, b = rev[m], x[m]
        num += np.sum(r & b) * np.sum(~r & ~b) / n; den += np.sum(r & ~b) * np.sum(~r & b) / n
    return float(num / den) if den > 0 else float("nan")


def test(d: pd.DataFrame, strata: np.ndarray, rng) -> dict:
    rev = d["rev"].to_numpy(bool)
    feats = {"TATA": d["has_TATA"].to_numpy(bool), "no_CGI": ~d["has_CGI"].to_numpy(bool),
             "burst": d["burst"].to_numpy(float)}
    stat = {"TATA": lambda r: mh_or(r, feats["TATA"], strata),
            "no_CGI": lambda r: mh_or(r, feats["no_CGI"], strata),
            "burst": lambda r: float(feats["burst"][r].mean() - feats["burst"][~r].mean())}
    groups = [np.flatnonzero(strata == s) for s in np.unique(strata)]
    obs = {k: f(rev) for k, f in stat.items()}
    null = {k: np.empty(B_PERM) for k in stat}
    for b in range(B_PERM):
        pr = rev.copy()
        for g in groups:
            pr[g] = rev[rng.permutation(g)]
        for k, f in stat.items():
            null[k][b] = f(pr)
    out = {}
    for k in stat:
        nl = null[k][np.isfinite(null[k])]
        lo = (1 + np.sum(nl <= obs[k])) / (len(nl) + 1); hi = (1 + np.sum(nl >= obs[k])) / (len(nl) + 1)
        out[k] = {"observed": obs[k], "null_median": float(np.median(nl)), "p_two_sided": float(min(1, 2 * min(lo, hi))),
                  "reversal_mean": float(np.mean(feats[k][rev])), "stable_mean": float(np.mean(feats[k][~rev]))}
    ps = sorted((out[k]["p_two_sided"], k) for k in out)
    run = 0.0
    for i, (p, k) in enumerate(ps):
        run = max(run, min(1.0, (len(ps) - i) * p)); out[k]["holm_p"] = run
    out["n_edges"], out["n_reversals"] = int(len(d)), int(rev.sum())
    return out


def main() -> None:
    seal = check_seal()
    rng = np.random.default_rng(SEED)
    prom = promoter_features()
    tr = pd.read_csv(FEATURES, sep="\t").set_index("ensg")
    lfc = np.column_stack([tr[f"logcpm_{t:02d}h"] - tr["logcpm_00h"] for t in TIMES])
    tf = pd.DataFrame({"ensg": tr.index, "burst": lfc.max(1), "peak_time_h": np.array(TIMES)[lfc.argmax(1)],
                       "net_0_48": (tr["logcpm_48h"] - tr["logcpm_00h"]).to_numpy()})
    feat = prom.merge(tf, on="ensg", how="inner")
    feat.to_csv(OUT_FEAT, sep="\t", index=False)

    e = pd.read_csv(CENSUS, usecols=["regulator", "target_ensg", "is_self", "kind", "direction", "baseMean_Rest"])
    e = e[~e["is_self"]].copy()
    e["rev"] = e["kind"].eq("rev")

    # frozen target sets, rule of scripts/analysis/target_theory_decisive.py: >= 2 reversals and at least one
    # non-reversing edge (910), single reversal orientation among them (631)
    n_all = e.groupby("target_ensg").size()
    t = e[e["rev"]].groupby("target_ensg")["direction"].agg(["size", "nunique", "first"])
    t = t[t["size"] < n_all.reindex(t.index)]
    multi = t[t["size"] >= 2]
    assert len(multi) == 910 and int((multi["nunique"] == 1).sum()) == 631, (len(multi), (multi["nunique"] == 1).sum())
    uni = multi[multi["nunique"] == 1].reset_index().merge(feat, left_on="target_ensg", right_on="ensg", how="inner")
    desc_target = {}
    for o, lab in (("lost_on_activation", "lost"), ("gained_on_activation", "gained")):
        u = uni[uni["first"] == o]
        desc_target[lab] = {"n_with_features": int(len(u)), "TATA_pct": float(100 * u["has_TATA"].mean()),
                            "CGI_pct": float(100 * u["has_CGI"].mean()), "burst_median": float(u["burst"].median()),
                            "net_0_48_median": float(u["net_0_48"].median()),
                            "peak_time_h_counts": u["peak_time_h"].value_counts().sort_index().to_dict()}

    def focal(regs):
        d = e[e["regulator"].isin(regs)].merge(feat, left_on="target_ensg", right_on="ensg", how="inner")
        d["q"] = pd.qcut(d["baseMean_Rest"].rank(method="first"), 4, labels=False)
        d["it"] = pd.qcut(d["net_0_48"].abs().rank(method="first"), 3, labels=False)
        return d
    d = focal(COACT)
    covered = {"edges_all": int(e["regulator"].isin(COACT).sum()), "edges_with_features": int(len(d))}
    primary = test(d, (d["regulator"] + "_" + d["q"].astype(str)).to_numpy(), rng)
    sens = test(d, (d["regulator"] + "_" + d["q"].astype(str) + "_" + d["it"].astype(str)).to_numpy(), rng)
    sec = {}
    for lab, regs in (("CCNC_only", ["CCNC"]), ("SAGA_only", SAGA)):
        dd = focal(regs)
        sec[lab] = test(dd, (dd["regulator"] + "_" + dd["q"].astype(str)).to_numpy(), rng)
    sig = [k for k in ("TATA", "no_CGI", "burst") if primary[k]["holm_p"] < 0.05]
    out = {"_what": "M24 co-activator promoter logic, pre-specified", "prespec_sha256": seal, "seed": SEED,
           "regulators": COACT, "coverage": covered, "promoter_annotated_genes": int(len(feat)),
           "primary": primary, "sensitivity_induction_tertile": sens, "secondary": sec,
           "target_level_descriptive_lost_vs_gained": desc_target,
           "decision": ("difference at co-activator reversal targets in: " + ", ".join(sig)) if sig
                       else "no promoter-class or induction difference at co-activator reversal targets"}
    OUT.write_text(json.dumps(out, indent=1, default=float))
    print(json.dumps({k: out[k] for k in ("coverage", "primary", "decision")}, indent=1, default=float))
    print(json.dumps({"sensitivity": {k: v for k, v in sens.items() if isinstance(v, dict)},
                      "target_level": desc_target}, indent=1, default=float))


if __name__ == "__main__":
    main()
