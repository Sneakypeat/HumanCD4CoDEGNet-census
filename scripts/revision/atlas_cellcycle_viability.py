#!/usr/bin/env python3
"""Per-cell cell-cycle scores, cell recovery and control-cell detection, over the full raw atlas.

Feeds three revision items, each analysed by its own local script:
  * R2.3 (A2 sub-item): does reversal burden track each perturbation's effect on proliferation
    and viability?                                            -> proliferation_viability.py
  * R3.5 (B3 part): does reversal prevalence track baseline expression, UMI depth and cell-cycle
    state, with depth and phase analysed together?            -> reversal_covariates_b3.py
  * R3.6 (B6): does target-level coherence persist after adjusting for baseline expression,
    induction, connectivity and detection?                    -> target_adjusted_coherence.py

Why per cell and why the full atlas. The only per-cell phase calls in hand are a 160,000-cell
sample (atlas_qc_cellcycle.py), about a dozen cells per perturbation, and they showed that the
phase call is partly a depth readout: non-G1 cells carry 1.9 to 2.3 times the UMI of G1 cells.
A per-perturbation proliferation measure therefore has to compare a knockdown's cells with
control cells AT THE SAME DEPTH, which needs every cell of every regulator. This script scores
the control cells and the cells of the 617 census-eligible regulators (plus a positive-control
panel of perturbations expected to impair activation-driven proliferation), and writes depth and
phase side by side so the comparison can be made per depth decile downstream.

Scoring is the Tirosh S / G2M score as in atlas_qc_cellcycle.py (scanpy score_genes_cell_cycle
logic): mean log1p(CP10K) of the signature genes minus the mean of control genes drawn from the
same expression bins (25 bins on control-cell mean log1p(CP10K)), phase G1 if both scores are
negative, else the larger. CP10K uses obs/total_counts, the denominator of the sufficient
statistics. The control-gene sets are fixed once, from control cells pooled over all eight
shards, with a fixed seed, and written to the output so the scores are reproducible.

Stages (so the eight shards run in parallel on the cluster; --stage all runs them in sequence):
  pass1 --shard D?_STATE  control cells only: per-gene detection, mean log1p(CP10K), mean CP10K;
                          per-perturbation and per-guide cell counts and mean UMI for EVERY
                          perturbation (the viability proxy needs them all)
  pass2 --shard D?_STATE  fixes the gene sets from all eight pass-1 outputs, then scores control
                          cells and the cells of the scored perturbations
  merge                   checks every shard used identical gene sets, concatenates, sanity-checks

Cell selection, categorical decoding and every structural trap (gene order differing by shard,
guide_type -1 cells, multi-guide cells in guide_group, condition-correlated low_quality) come from
the production atlas_extract.py that built the sufficient statistics, imported, not re-derived.

Writes into --out-dir:
  cellcycle_percell.csv.gz        donor,state,is_ntc,guide_id,perturbed_gene,n_umi,n_genes,
                                  S_score,G2M_score,phase
  ntc_gene_stats.csv.gz           gene_ensg,symbol,donor,state,n_ntc,det_frac,mean_log1p,mean_cp10k
  perturbation_counts.csv.gz      donor,state,perturbed_gene,n_cells,mean_umi  (perturbed_gene
                                  'NTC' is the control pool)
  guide_counts.csv.gz             donor,state,guide_id,perturbed_gene,n_cells
  atlas_cellcycle_viability.json  gene sets, control-gene sets, per-shard counts, sanity checks
Intermediates go to --out-dir/partial/.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

DONORS = ("D1", "D2", "D3", "D4")
STATES = ("Rest", "Stim48hr")
SHARDS = [f"{d}_{s}" for d in DONORS for s in STATES]
N_BINS = 25
MIN_SIG_MAPPED = 40          # 43 S and 54 G2M symbols requested; module constant for the test
MIN_NTC_CELLS = 10_000       # real shards carry 74k-88k

S_GENES = ("MCM5 PCNA TYMS FEN1 MCM2 MCM4 RRM1 UNG GINS2 MCM6 CDCA7 DTL PRIM1 UHRF1 CENPU HELLS "
           "RFC2 RPA2 NASP RAD51AP1 GMNN WDR76 SLBP CCNE2 UBR7 POLD3 MSH2 ATAD2 RAD51 RRM2 CDC45 "
           "CDC6 EXO1 TIPIN DSCC1 BLM CASP8AP2 USP1 CLSPN POLA1 CHAF1B BRIP1 E2F8").split()
G2M_GENES = ("HMGB2 CDK1 NUSAP1 UBE2C BIRC5 TPX2 TOP2A NDC80 CKS2 NUF2 CKS1B MKI67 TMPO CENPF "
             "TACC3 PIMREG SMC4 CCNB2 CKAP2L CKAP2 AURKB BUB1 KIF11 ANP32E TUBB4B GTSE1 KIF20B "
             "HJURP CDCA3 JPT1 CDC20 TTK CDC25C KIF2C RANGAP1 NCAPD2 DLGAP5 CDCA2 CDCA8 ECT2 "
             "KIF23 HMMR AURKA PSRC1 ANLN LBR CKAP5 CENPE CTCF NEK2 G2E3 GAS2L3 CBX5 CENPA").split()
# same documented aliases as atlas_qc_cellcycle.py, tried only if the modern symbol is absent
ALIASES = {"CENPU": ["MLF1IP", "PBIP1"], "PIMREG": ["FAM64A", "CATS"], "JPT1": ["HN1"],
           "CCNE2": ["CYCE2"], "TUBB4B": ["TUBB2C"], "GAS2L3": ["G2L3"],
           "CASP8AP2": ["FLASH"], "DSCC1": ["DCC1"]}
# perturbations expected to impair activation-driven proliferation: TCR-proximal signalling,
# CD28 co-stimulation, IL-2 signalling, MYC and G1 cyclin-CDK. None is a signature gene, so a
# knockdown cannot lower its own score. Absent perturbations are recorded, not fatal.
POSITIVE_CONTROLS = ("CD3E CD3D CD3G CD247 ZAP70 LCP2 LAT VAV1 PLCG1 CD28 IL2RA IL2RB JAK1 "
                     "JAK3 STAT5B MYC CDK6 CCND3 CCND2 MTOR RPTOR").split()
PRIOR_SAMPLE = {"Rest": {"frac_nonG1": 0.4735, "umi_ratio_nonG1_over_G1": 1.892},
                "Stim48hr": {"frac_nonG1": 0.9117, "umi_ratio_nonG1_over_G1": 2.261}}


def var_ids(h: h5py.File, AX) -> np.ndarray:
    ik = h["var"].attrs.get("_index", "_index")
    ik = ik.decode() if isinstance(ik, bytes) else ik
    return AX.decode(h["var"][ik][:])


def map_symbols(symbols, sym2ens: dict) -> tuple[list, list, list, dict]:
    ens, used, missing, alias_used = [], [], [], {}
    for s in symbols:
        e = sym2ens.get(s)
        if e is None:
            for alt in ALIASES.get(s, []):
                if alt in sym2ens:
                    e, alias_used[s] = sym2ens[alt], alt
                    break
        if e is None:
            missing.append(s)
            continue
        ens.append(e)
        used.append(s)
    return ens, used, missing, alias_used


def control_genes(sig_idx: np.ndarray, obs_cut: np.ndarray, ctrl_size: int,
                  rng: np.random.Generator) -> np.ndarray:
    """scanpy score_genes control set: per expression bin of the signature, ctrl_size genes."""
    ctrl: set[int] = set()
    sig = set(sig_idx.tolist())
    for cut in np.unique(obs_cut[sig_idx]):
        r = np.flatnonzero(obs_cut == cut)
        if ctrl_size < len(r):
            r = np.sort(r[rng.choice(len(r), size=ctrl_size, replace=False)])
        ctrl |= set(r.tolist()) - sig
    return np.array(sorted(ctrl), dtype=np.int64)


class Ctx:
    """Reference gene order (first shard), symbol map and the scored perturbation set."""

    def __init__(self, data: Path, ensg_map: Path, AX):
        self.AX, self.data = AX, data
        for sh in SHARDS:
            assert (data / f"{sh}.assigned_guide.h5ad").exists(), f"missing shard {sh}"
        self.regmap = pd.read_csv(ensg_map)
        assert self.regmap.regulator_ensg.is_unique and len(self.regmap) >= 600, len(self.regmap)
        with h5py.File(data / f"{SHARDS[0]}.assigned_guide.h5ad", "r") as h:
            self.ref_ids = var_ids(h, AX)
            self.ref_sym = AX.decode(h["var"]["gene_name"][:])
            ens = AX.decode(h["var"]["gene_ids"][:]) if "gene_ids" in h["var"] else self.ref_ids
        assert list(self.ref_ids) == list(ens), "var index is not gene_ids"
        self.G = len(self.ref_ids)
        self.sym2ens: dict = {}
        for sy, e in zip(self.ref_sym, self.ref_ids):
            self.sym2ens.setdefault(sy, e)   # first occurrence wins, as in atlas_qc_cellcycle.py
        self.ref_pos = pd.Series(np.arange(self.G), index=self.ref_ids)
        self.pc_ens, self.pc_sym, self.pc_missing, _ = map_symbols(POSITIVE_CONTROLS, self.sym2ens)
        self.scored = sorted(set(self.regmap.regulator_ensg) | set(self.pc_ens))

    def open(self, shard: str):
        """Open a shard; return handle, column map to the reference, and the production selection."""
        donor, state = shard.split("_")
        h = h5py.File(self.data / f"{shard}.assigned_guide.h5ad", "r")
        vids = var_ids(h, self.AX)
        assert set(vids) == set(self.ref_ids), f"{shard}: gene set differs from reference"
        col_to_ref = self.ref_pos.loc[vids].to_numpy()
        indptr = h["X/indptr"][:]
        sel = self.AX.cell_selection(h, donor, state, len(indptr) - 1)
        return h, donor, state, col_to_ref, indptr, sel


def pass1(ctx: Ctx, shard: str, part: Path) -> None:
    h, donor, state, col_to_ref, indptr, sel = ctx.open(shard)
    with h:
        AX = ctx.AX
        total = h["obs/total_counts"][:].astype(np.float64)
        pert = AX.read_categorical(h, "perturbed_gene_id")
        gid = AX.read_categorical(h, "guide_id")
        ntc = np.flatnonzero(sel["is_ntc"])
        assert len(ntc) >= MIN_NTC_CELLS, f"{shard}: {len(ntc)} NTC cells"
        G = ctx.G
        s_log, s_cp, nnz = np.zeros(G), np.zeros(G), np.zeros(G)
        Xd, Xi = h["X/data"], h["X/indices"]
        for r in ntc:
            lo, hi = int(indptr[r]), int(indptr[r + 1])
            if hi <= lo:
                continue
            j = col_to_ref[Xi[lo:hi]]
            cp = Xd[lo:hi].astype(np.float64) * (1e4 / total[r])
            s_log[j] += np.log1p(cp)
            s_cp[j] += cp
            nnz[j] += 1
        ko = sel["is_ko"]
        kp = pd.DataFrame({"perturbed_gene": pert[ko], "umi": total[ko], "guide_id": gid[ko]})
        agg = kp.groupby("perturbed_gene").umi.agg(["size", "mean"]).reset_index()
        agg.columns = ["perturbed_gene", "n_cells", "mean_umi"]
        agg = pd.concat([agg, pd.DataFrame({"perturbed_gene": ["NTC"], "n_cells": [len(ntc)],
                                            "mean_umi": [float(total[ntc].mean())]})])
        agg.insert(0, "state", state)
        agg.insert(0, "donor", donor)
        gk = kp.groupby(["guide_id", "perturbed_gene"]).size().rename("n_cells").reset_index()
        gn = pd.Series(gid[ntc]).value_counts().rename_axis("guide_id").rename("n_cells")
        gk = pd.concat([gk, gn.reset_index().assign(perturbed_gene="NTC")])
        gk.insert(0, "state", state)
        gk.insert(0, "donor", donor)
        counts = {**sel["counts"], "n_scored_perturbation_cells": int(np.isin(pert[ko], ctx.scored).sum())}
    np.savez(part / f"pass1_{shard}.npz", s_log=s_log, s_cp=s_cp, nnz=nnz, n_ntc=len(ntc),
             ref_ids=ctx.ref_ids.astype(str))
    agg.to_csv(part / f"pert_{shard}.csv", index=False)
    gk.to_csv(part / f"guide_{shard}.csv", index=False)
    (part / f"counts_{shard}.json").write_text(json.dumps(counts, indent=1, default=int))
    print(f"[pass1 {shard}] ntc={len(ntc)} ko={int(ko.sum())}", flush=True)


def gene_sets(ctx: Ctx, part: Path, seed: int) -> dict:
    """Fixed signature and control-gene sets from control cells pooled over all eight shards."""
    pooled, n = np.zeros(ctx.G), 0
    for sh in SHARDS:
        z = np.load(part / f"pass1_{sh}.npz")
        assert list(z["ref_ids"].astype(str)) == list(ctx.ref_ids), f"{sh}: reference order differs"
        pooled += z["s_log"]
        n += int(z["n_ntc"])
    obs_avg = pooled / n
    n_items = int(np.round(ctx.G / (N_BINS - 1)))
    obs_cut = pd.Series(obs_avg).rank(method="min").to_numpy() // n_items
    s_ens, s_sym, s_missing, s_alias = map_symbols(S_GENES, ctx.sym2ens)
    g_ens, g_sym, g_missing, g_alias = map_symbols(G2M_GENES, ctx.sym2ens)
    assert len(s_ens) >= MIN_SIG_MAPPED and len(g_ens) >= MIN_SIG_MAPPED, (len(s_ens), len(g_ens))
    s_idx, g_idx = ctx.ref_pos.loc[s_ens].to_numpy(), ctx.ref_pos.loc[g_ens].to_numpy()
    ctrl_size = min(len(s_idx), len(g_idx))
    rng = np.random.default_rng(seed)
    s_ctrl = control_genes(s_idx, obs_cut, ctrl_size, rng)
    g_ctrl = control_genes(g_idx, obs_cut, ctrl_size, rng)
    wS, wG = np.zeros(ctx.G), np.zeros(ctx.G)
    wS[s_idx] += 1.0 / len(s_idx)
    wS[s_ctrl] -= 1.0 / len(s_ctrl)
    wG[g_idx] += 1.0 / len(g_idx)
    wG[g_ctrl] -= 1.0 / len(g_ctrl)
    return {"wS": wS, "wG": wG, "n_ntc_pooled": n,
            "meta": {"seed": seed, "n_bins": N_BINS, "n_items_per_bin": n_items, "ctrl_size": ctrl_size,
                     "S_mapped": s_sym, "S_missing": s_missing, "S_alias_used": s_alias,
                     "G2M_mapped": g_sym, "G2M_missing": g_missing, "G2M_alias_used": g_alias,
                     "S_control_genes": [str(ctx.ref_ids[i]) for i in s_ctrl],
                     "G2M_control_genes": [str(ctx.ref_ids[i]) for i in g_ctrl]}}


def pass2(ctx: Ctx, shard: str, part: Path, gs: dict) -> None:
    wS, wG = gs["wS"], gs["wG"]
    h, donor, state, col_to_ref, indptr, sel = ctx.open(shard)
    with h:
        AX = ctx.AX
        total = h["obs/total_counts"][:].astype(np.float64)
        pert = AX.read_categorical(h, "perturbed_gene_id")
        gid = AX.read_categorical(h, "guide_id")
        rows = np.flatnonzero(sel["is_ntc"] | (sel["is_ko"] & np.isin(pert, ctx.scored)))
        S, G2 = np.zeros(len(rows)), np.zeros(len(rows))
        ng = np.zeros(len(rows), dtype=np.int64)
        Xd, Xi = h["X/data"], h["X/indices"]
        for k, r in enumerate(rows):              # ascending, so reads move forward in the file
            lo, hi = int(indptr[r]), int(indptr[r + 1])
            if hi <= lo:
                continue
            j = col_to_ref[Xi[lo:hi]]
            v = np.log1p(Xd[lo:hi].astype(np.float64) * (1e4 / total[r]))
            S[k], G2[k], ng[k] = v @ wS[j], v @ wG[j], hi - lo
        is_ntc = sel["is_ntc"][rows]
    phase = np.where((S < 0) & (G2 < 0), "G1", np.where(G2 > S, "G2M", "S"))
    pd.DataFrame({"donor": donor, "state": state, "is_ntc": is_ntc, "guide_id": gid[rows],
                  "perturbed_gene": np.where(is_ntc, "NTC", pert[rows]), "n_umi": total[rows],
                  "n_genes": ng, "S_score": S, "G2M_score": G2, "phase": phase}
                 ).to_csv(part / f"cells_{shard}.csv.gz", index=False, float_format="%.6g")
    (part / f"genesets_{shard}.json").write_text(json.dumps(gs["meta"], sort_keys=True))
    print(f"[pass2 {shard}] scored {len(rows)} cells", flush=True)


def merge(ctx: Ctx, part: Path, out: Path) -> None:
    metas = [json.loads((part / f"genesets_{sh}.json").read_text()) for sh in SHARDS]
    assert all(m == metas[0] for m in metas), "shards were scored with different gene sets"
    C = pd.concat([pd.read_csv(part / f"cells_{sh}.csv.gz") for sh in SHARDS], ignore_index=True)
    P = pd.concat([pd.read_csv(part / f"pert_{sh}.csv") for sh in SHARDS], ignore_index=True)
    Gk = pd.concat([pd.read_csv(part / f"guide_{sh}.csv") for sh in SHARDS], ignore_index=True)
    assert not P.duplicated(["donor", "state", "perturbed_gene"]).any()
    ntc_rows = []
    for sh in SHARDS:
        z = np.load(part / f"pass1_{sh}.npz")
        d, s = sh.split("_")
        n = int(z["n_ntc"])
        ntc_rows.append(pd.DataFrame({"gene_ensg": ctx.ref_ids, "symbol": ctx.ref_sym, "donor": d,
                                      "state": s, "n_ntc": n, "det_frac": z["nnz"] / n,
                                      "mean_log1p": z["s_log"] / n, "mean_cp10k": z["s_cp"] / n}))
    found = set(C.perturbed_gene) - {"NTC"}
    missing_regs = sorted(set(ctx.regmap.regulator_ensg) - found)
    assert len(missing_regs) <= 0.02 * len(ctx.regmap), f"{len(missing_regs)} regulators without cells"
    # every scored cell of the pass-2 table must be counted in pass 1 (same selection both passes)
    n2 = C.groupby(["donor", "state", "perturbed_gene"]).size().rename("n2").reset_index()
    chk = n2.merge(P, on=["donor", "state", "perturbed_gene"], how="left")
    assert (chk.n2 == chk.n_cells).all(), "pass-1 and pass-2 cell counts disagree"
    sanity = {}
    for st, d in C[C.is_ntc].groupby("state"):
        g1 = d.phase == "G1"
        sanity[st] = {"n_ntc_cells": int(len(d)), "frac_nonG1": float((~g1).mean()),
                      "umi_ratio_nonG1_over_G1": float(d.n_umi[~g1].median() / d.n_umi[g1].median())}
    C.to_csv(out / "cellcycle_percell.csv.gz", index=False, float_format="%.6g")
    pd.concat(ntc_rows, ignore_index=True).to_csv(out / "ntc_gene_stats.csv.gz", index=False,
                                                  float_format="%.6g")
    P.to_csv(out / "perturbation_counts.csv.gz", index=False, float_format="%.6g")
    Gk.to_csv(out / "guide_counts.csv.gz", index=False)
    meta = {"_what": "per-cell Tirosh S/G2M scores, control-cell gene stats, per-perturbation counts",
            **metas[0],
            "positive_controls_mapped": dict(zip(ctx.pc_sym, ctx.pc_ens)),
            "positive_controls_missing_in_var": ctx.pc_missing,
            "n_regulators": int(len(ctx.regmap)), "regulators_without_cells": missing_regs,
            "n_cells_scored": int(len(C)),
            "per_shard": {sh: json.loads((part / f"counts_{sh}.json").read_text()) for sh in SHARDS},
            "ntc_sanity": sanity, "prior_160k_sample_for_comparison": PRIOR_SAMPLE}
    (out / "atlas_cellcycle_viability.json").write_text(json.dumps(meta, indent=1))
    print(json.dumps(sanity, indent=1))
    print("DONE_OK", flush=True)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", required=True)
    ap.add_argument("--extract-dir", required=True, help="dir holding the production atlas_extract.py")
    ap.add_argument("--ensg-map", required=True, help="regulator_ensg_map.csv (617 regulators)")
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--stage", choices=("all", "pass1", "pass2", "merge"), default="all")
    ap.add_argument("--shard", choices=SHARDS, default=None)
    ap.add_argument("--seed", type=int, default=20261124)
    a = ap.parse_args()
    sys.path.insert(0, str(Path(a.extract_dir).resolve()))
    import atlas_extract as AX  # noqa: E402  production cell selection, imported not re-derived

    out = Path(a.out_dir)
    part = out / "partial"
    part.mkdir(parents=True, exist_ok=True)
    ctx = Ctx(Path(a.data), Path(a.ensg_map), AX)
    if a.stage in ("pass1", "pass2"):
        assert a.shard, "--shard is required for pass1 and pass2"
    if a.stage == "pass1":
        pass1(ctx, a.shard, part)
    elif a.stage == "pass2":
        pass2(ctx, a.shard, part, gene_sets(ctx, part, a.seed))
    elif a.stage == "merge":
        merge(ctx, part, out)
    else:
        for sh in SHARDS:
            pass1(ctx, sh, part)
        gs = gene_sets(ctx, part, a.seed)
        for sh in SHARDS:
            pass2(ctx, sh, part, gs)
        merge(ctx, part, out)


if __name__ == "__main__":
    main()
