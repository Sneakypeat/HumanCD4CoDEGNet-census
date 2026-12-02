#!/usr/bin/env python3
"""M22: direct TF binding on reversing versus stable census edges, as pre-specified in
PRESPEC_mechanism_M22_M24.md (refuses to run if that file changed).

Gate first: a TF's ChIP-bound genes must be enriched among genes its own knockdown changes
(adjusted p < 0.1 in Rest or Stim48hr), one-sided Fisher p < 0.05 and OR > 1.25; at least 3 TFs must
pass. Then, on gate-passing TFs: Mantel–Haenszel OR of binding, reversal versus stable edges, over
regulator × target baseMean_Rest quartile strata; two-sided permutation p (binding shuffled within
strata, B = 10,000); regulator-cluster bootstrap 95% interval (2,000); leave-one-regulator-out range.
Binding = ChIP-Atlas score > 0 in at least one primary T-cell experiment, ±5 kb of the TSS.

Writes data/mechanism/m22_direct_binding.json and m22_direct_binding_edges.tsv
"""
from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

ROOT = Path(__file__).resolve().parents[2]
CODEG = ROOT.parent
sys.path[:0] = [str(ROOT / "scripts"), str(ROOT / "scripts/analysis")]
sys.path.insert(0, str(ROOT / "scripts/mechanism"))
from arce_protein_rna_concordance import ZHU, categorical  # noqa: E402
from direct_binding_preflight import classify  # noqa: E402

PRESPEC = ROOT / "docs/prereg/PRESPEC_mechanism_M22_M24.md"
SEAL = ROOT / "docs/prereg/PRESPEC_mechanism_M22_M24.sha256"
CHIP = CODEG / "data/external/chipatlas"
CENSUS = ROOT / "data/census/census_master_edges.csv.gz"
OUT = ROOT / "data/mechanism/m22_direct_binding.json"
OUT_EDGES = ROOT / "data/mechanism/m22_direct_binding_edges.tsv"
ANTIGEN = {"STAT5B": "STAT5B", "STAT3": "STAT3", "GATA3": "GATA3", "BATF": "BATF", "CBFB": "RUNX1"}
SEED, B_PERM, B_BOOT = 20261024, 10000, 2000
GATE_P, GATE_OR, MIN_PASS = 0.05, 1.25, 3


def check_seal() -> str:
    got = hashlib.sha256(PRESPEC.read_bytes()).hexdigest()
    if got != SEAL.read_text().split()[0]:
        raise SystemExit("PRESPEC_mechanism_M22_M24.md changed after sealing")
    return got


def bound_sets(antigen: str, window: int) -> dict[str, set[str]]:
    """Genes bound in >=1 experiment of each tier; plus >=2 primary experiments."""
    t = pd.read_csv(CHIP / f"{antigen}.{window}.tsv", sep="\t")
    exp_cols = [c for c in t.columns if c.startswith("SRX") and "|" in c]
    cls = {c: classify(c.split("|", 1)[1]) for c in exp_cols}
    prim = [c for c in exp_cols if cls[c] == "primary_t"]
    tier2 = [c for c in exp_cols if cls[c] in ("primary_t", "jurkat", "t_all_line")]
    genes = t["Target_genes"].astype(str)
    out = {"n_primary_experiments": len(prim), "n_tier2_experiments": len(tier2)}
    out["primary"] = set(genes[(t[prim] > 0).any(axis=1)]) if prim else set()
    out["tier2"] = set(genes[(t[tier2] > 0).any(axis=1)]) if tier2 else set()
    out["primary_ge2"] = set(genes[(t[prim] > 0).sum(axis=1) >= 2]) if len(prim) >= 2 else None
    return out


def mh_or(rev: np.ndarray, bound: np.ndarray, strata: np.ndarray) -> float:
    num = den = 0.0
    for s in np.unique(strata):
        m = strata == s
        r, b = rev[m], bound[m]
        n = m.sum()
        a = np.sum(r & b); bb = np.sum(r & ~b); c = np.sum(~r & b); d = np.sum(~r & ~b)
        num += a * d / n; den += bb * c / n
    return float(num / den) if den > 0 else float("nan")


def main() -> None:
    seal = check_seal()
    rng = np.random.default_rng(SEED)

    with h5py.File(ZHU, "r") as f:
        names = categorical(f["var"], "gene_name").astype(str)
        tcg = categorical(f["obs"], "target_contrast_gene_name").astype(str)
        cond = categorical(f["obs"], "culture_condition").astype(str)
        rows = {(g, c): i for i, (g, c) in enumerate(zip(tcg, cond)) if c in ("Rest", "Stim48hr")}
        adj = {tf: np.vstack([f["layers/adj_p_value"][rows[(tf, s)], :] for s in ("Rest", "Stim48hr")])
               for tf in ANTIGEN}
    universe_all = pd.Index(names)

    gate, chip = [], {}
    for tf, ag in ANTIGEN.items():
        chip[tf] = {w: bound_sets(ag, w) for w in (1, 5, 10)}
        bset = chip[tf][5]["primary"]
        keep = universe_all != tf
        responders = np.nanmin(np.where(np.isnan(adj[tf]), 1.0, adj[tf]), axis=0) < 0.1
        is_b = universe_all.isin(bset)
        r, b = responders[keep], is_b[keep]
        table = [[int(np.sum(r & b)), int(np.sum(r & ~b))], [int(np.sum(~r & b)), int(np.sum(~r & ~b))]]
        odds, p = fisher_exact(table, alternative="greater")
        gate.append({"tf": tf, "antigen": ag, "primary_experiments": chip[tf][5]["n_primary_experiments"],
                     "responders": int(r.sum()), "bound_genes": int(b.sum()),
                     "bound_share_responders": table[0][0] / max(r.sum(), 1),
                     "bound_share_others": table[1][0] / max((~r).sum(), 1),
                     "odds_ratio": float(odds), "p_one_sided": float(p),
                     "passed": bool(p < GATE_P and odds > GATE_OR)})
    gate_df = pd.DataFrame(gate)
    passing = gate_df.loc[gate_df["passed"], "tf"].tolist()
    print(gate_df.round(4).to_string(index=False))

    e = pd.read_csv(CENSUS, usecols=["regulator", "target", "target_ensg", "is_self", "kind",
                                     "direction", "baseMean_Rest"])
    e = e[~e["is_self"] & e["regulator"].isin(ANTIGEN)].copy()
    e["rev"] = e["kind"].eq("rev")
    for w in (1, 5, 10):
        for tier in ("primary", "tier2", "primary_ge2"):
            e[f"bound_{tier}_{w}kb"] = [
                (t in chip[r][w][tier]) if chip[r][w][tier] is not None else np.nan
                for r, t in zip(e["regulator"], e["target"])]
    e.to_csv(OUT_EDGES, sep="\t", index=False)

    out = {"_what": "M22 direct TF binding, pre-specified", "prespec_sha256": seal, "seed": SEED,
           "gate": gate, "passing_tfs": passing, "min_passing_required": MIN_PASS,
           "census_edges_per_tf": e.groupby("regulator")["rev"].agg(["sum", "size"]).rename(
               columns={"sum": "reversals", "size": "edges"}).to_dict("index")}
    if len(passing) < MIN_PASS:
        out["decision"] = f"NOT INFORMATIVE: {len(passing)} TF(s) passed the positive-control gate"
        OUT.write_text(json.dumps(out, indent=1, default=float)); print(out["decision"]); return

    def analyse(col: str, tfs: list[str], with_inference: bool) -> dict:
        d = e[e["regulator"].isin(tfs)].dropna(subset=[col]).copy()
        d["q"] = pd.qcut(d["baseMean_Rest"].rank(method="first"), 4, labels=False)
        strata = (d["regulator"] + "_" + d["q"].astype(str)).to_numpy()
        rev = d["rev"].to_numpy(bool); bnd = d[col].to_numpy(bool)
        res = {"edges": int(len(d)), "reversals": int(rev.sum()),
               "bound_share_reversal": float(bnd[rev].mean()), "bound_share_stable": float(bnd[~rev].mean()),
               "mh_or": mh_or(rev, bnd, strata)}
        if not with_inference:
            return res
        groups = [np.flatnonzero(strata == s) for s in np.unique(strata)]
        null = np.empty(B_PERM)
        for i in range(B_PERM):
            perm = bnd.copy()
            for g in groups:
                perm[g] = bnd[rng.permutation(g)]
            null[i] = mh_or(rev, perm, strata)
        null = null[np.isfinite(null)]
        lo = (1 + np.sum(null <= res["mh_or"])) / (len(null) + 1)
        hi = (1 + np.sum(null >= res["mh_or"])) / (len(null) + 1)
        regs = d["regulator"].unique()
        boots = []
        for _ in range(B_BOOT):
            pick = rng.choice(regs, len(regs), replace=True)
            parts = [d[d["regulator"] == r].assign(_k=k) for k, r in enumerate(pick)]
            bd = pd.concat(parts)
            bs = (bd["_k"].astype(str) + "_" + bd["q"].astype(str)).to_numpy()
            boots.append(mh_or(bd["rev"].to_numpy(bool), bd[col].to_numpy(bool), bs))
        loro = {r: mh_or(rev[d["regulator"].to_numpy() != r], bnd[d["regulator"].to_numpy() != r],
                         strata[d["regulator"].to_numpy() != r]) for r in regs}
        res.update({"null_median": float(np.median(null)),
                    "perm_p_two_sided": float(min(1.0, 2 * min(lo, hi))),
                    "bootstrap_ci95": [float(np.nanquantile(boots, 0.025)), float(np.nanquantile(boots, 0.975))],
                    "loro_range": [float(min(loro.values())), float(max(loro.values()))]})
        return res

    primary = analyse("bound_primary_5kb", passing, True)
    primary["decision"] = ("supports direct switching (H2): reversal edges more often bound"
                           if primary["mh_or"] > 1 and primary["perm_p_two_sided"] < 0.05
                           else "reversal edges are not more often bound than stable edges")
    secondary = {col: analyse(col, passing, False)
                 for col in ("bound_primary_1kb", "bound_primary_10kb", "bound_tier2_5kb", "bound_primary_ge2_5kb")}
    per_tf = {}
    for tf in passing:
        d = e[e["regulator"] == tf]
        rev, b = d["rev"].to_numpy(bool), d["bound_primary_5kb"].to_numpy(bool)
        a, bb, c, dd = np.sum(rev & b), np.sum(rev & ~b), np.sum(~rev & b), np.sum(~rev & ~b)
        per_tf[tf] = {"reversals": int(rev.sum()), "stable": int((~rev).sum()),
                      "bound_rev": int(a), "bound_stable": int(c),
                      "or_haldane": float((a + .5) * (dd + .5) / ((bb + .5) * (c + .5)))}
    out.update({"primary": primary, "secondary_descriptive": secondary, "per_tf_descriptive": per_tf,
                "decision": primary["decision"]})
    OUT.write_text(json.dumps(out, indent=1, default=float))
    print(json.dumps({k: out[k] for k in ("passing_tfs", "primary", "per_tf_descriptive")}, indent=1, default=float))
    print(json.dumps(secondary, indent=1, default=float))


if __name__ == "__main__":
    main()
