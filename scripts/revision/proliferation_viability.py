#!/usr/bin/env python3
"""A2 sub-item (R2.3): does reversal burden track each knockdown's effect on proliferation or
viability?

Reviewer 2's mechanism is that a knockdown which slows activation makes induced genes read low at
48 h whatever their resting effect. A knockdown that kills cells or stops them dividing reaches
the same result by another route, so the rebuttal promised to test it. Two proxies per
perturbation, both from the full raw atlas (atlas_cellcycle_viability.py, every cell of the 617
census-eligible regulators and every control cell):

  Recovery (viability / expansion). Each donor's transduced pool was split into a resting and a
  stimulated arm. A knockdown that kills cells or blocks their expansion during the 48 h of
  stimulation is under-represented in the stimulated arm relative to the resting arm. Per donor,
      recovery = log2[(cells at 48 h / cells at rest) for the knockdown
                      / (cells at 48 h / cells at rest) for the control pool],
  averaged over donors. Guide representation in the library cancels inside the ratio.

  Proliferation, depth-matched. The phase call in this atlas is partly a sequencing-depth readout
  (non-G1 cells carry 1.9 to 2.3 times the UMI), so a knockdown's non-G1 fraction is compared with
  control cells AT THE SAME DEPTH: control cells are cut into UMI deciles per donor and state, the
  knockdown's cells are placed in the same deciles, and
      proliferation index = observed non-G1 fraction - sum_d w_d * control non-G1 fraction in d,
  with w_d the knockdown's share of cells in decile d; averaged over donors. A knockdown that
  changes depth alone therefore scores zero. The 48 h index is the one that measures
  activation-driven division; the resting index is reported alongside.

Calibration. Each non-targeting guide is scored the same way against the control pool, giving
the spread expected from noise alone. A positive-control panel (TCR-proximal signalling, CD28,
IL-2 signalling, MYC, G1 cyclin-CDK), scored in the same job, must show reduced 48 h proliferation
for the proxy to be trusted.

Test. Reversal burden (census reversals / census edges, the published rate, checked equal to
activation_blunting.per_regulator.csv) against each proxy: Spearman, partial Spearman on
out-degree, partial on out-degree and the activation score, and a rank regression of burden
on all of them together.

Writes data/revision/proliferation_viability.json
       data/revision/proliferation_viability.per_regulator.csv
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy import stats

ROOT = Path(__file__).resolve().parents[2]
REV = ROOT / "data/revision"
CCV = REV / "cellcycle_viability"
DONORS = ("D1", "D2", "D3", "D4")
STATES = ("Rest", "Stim48hr")
MIN_CELLS = 20              # per knockdown, donor and state, for either proxy
S_G2M = set(("MCM5 PCNA TYMS FEN1 MCM2 MCM4 RRM1 UNG GINS2 MCM6 CDCA7 DTL PRIM1 UHRF1 CENPU HELLS "
             "RFC2 RPA2 NASP RAD51AP1 GMNN WDR76 SLBP CCNE2 UBR7 POLD3 MSH2 ATAD2 RAD51 RRM2 CDC45 "
             "CDC6 EXO1 TIPIN DSCC1 BLM CASP8AP2 USP1 CLSPN POLA1 CHAF1B BRIP1 E2F8 HMGB2 CDK1 "
             "NUSAP1 UBE2C BIRC5 TPX2 TOP2A NDC80 CKS2 NUF2 CKS1B MKI67 TMPO CENPF TACC3 PIMREG "
             "SMC4 CCNB2 CKAP2L CKAP2 AURKB BUB1 KIF11 ANP32E TUBB4B GTSE1 KIF20B HJURP CDCA3 JPT1 "
             "CDC20 TTK CDC25C KIF2C RANGAP1 NCAPD2 DLGAP5 CDCA2 CDCA8 ECT2 KIF23 HMMR AURKA PSRC1 "
             "ANLN LBR CKAP5 CENPE CTCF NEK2 G2E3 GAS2L3 CBX5 CENPA").split())


def spearman(x, y) -> dict:
    ok = np.isfinite(x) & np.isfinite(y)
    r = stats.spearmanr(x[ok], y[ok])
    return {"rho": float(r.statistic), "p": float(r.pvalue), "n": int(ok.sum())}


def partial_spearman(x, y, Z) -> dict:
    """Spearman of x and y after regressing the ranks of every column of Z out of both."""
    Z = np.column_stack([Z]) if np.ndim(Z) == 1 else np.asarray(Z)
    ok = np.isfinite(x) & np.isfinite(y) & np.isfinite(Z).all(axis=1)
    rx, ry = stats.rankdata(x[ok]), stats.rankdata(y[ok])
    A = np.column_stack([np.ones(ok.sum())] + [stats.rankdata(z) for z in Z[ok].T])
    res = lambda a: a - A @ np.linalg.lstsq(A, a, rcond=None)[0]      # noqa: E731
    r = stats.pearsonr(res(rx), res(ry))
    return {"rho": float(r.statistic), "p": float(r.pvalue), "n": int(ok.sum())}


def rank_model(M: pd.DataFrame, cols: list, base_cols: list) -> dict:
    """OLS of rank(burden) on standardised ranks of cols (HC3), and the R2 the non-base columns add."""
    rk = lambda s: (stats.rankdata(s) - stats.rankdata(s).mean()) / stats.rankdata(s).std(ddof=1)  # noqa: E731
    Xr = sm.add_constant(pd.DataFrame({c: rk(M[c].to_numpy(float)) for c in cols}, index=M.index))
    yr = rk(M.burden.to_numpy(float))
    full = sm.OLS(yr, Xr).fit(cov_type="HC3")
    base = sm.OLS(yr, Xr[["const"] + base_cols]).fit()
    ci = full.conf_int()
    return {"n_regulators": int(len(M)),
            "_model": "rank(burden) ~ ranks of covariates, standardised; OLS, HC3",
            "per_sd_rank_coef": {c: {"coef": float(full.params[c]),
                                     "ci": [float(ci.loc[c, 0]), float(ci.loc[c, 1])],
                                     "p": float(full.pvalues[c])} for c in cols},
            "r2_base": float(base.rsquared), "r2_full": float(full.rsquared),
            "r2_added": float(full.rsquared - base.rsquared), "base_columns": base_cols}


def depth_matched_index(C: pd.DataFrame, group_col: str, groups=None) -> pd.DataFrame:
    """Observed minus depth-expected non-G1 fraction (and max cell-cycle score), per group,
    donor and state; deciles cut on the control cells of that donor and state."""
    rows = []
    for (donor, state), d in C.groupby(["donor", "state"]):
        ntc = d[d.is_ntc]
        cuts = np.quantile(ntc.n_umi, np.linspace(0.1, 0.9, 9))
        nd = np.searchsorted(cuts, ntc.n_umi, side="right")
        p_ntc = pd.Series(ntc.nonG1.to_numpy()).groupby(nd).mean().reindex(range(10)).to_numpy()
        m_ntc = pd.Series(ntc.cc_max.to_numpy()).groupby(nd).mean().reindex(range(10)).to_numpy()
        sub = d if groups is None else d[d[group_col].isin(groups)]
        dec = np.searchsorted(cuts, sub.n_umi, side="right")
        sub = sub.assign(exp_nonG1=p_ntc[dec], exp_cc=m_ntc[dec])
        g = sub.groupby(group_col).agg(n=("nonG1", "size"), obs=("nonG1", "mean"),
                                       exp=("exp_nonG1", "mean"), obs_cc=("cc_max", "mean"),
                                       exp_cc=("exp_cc", "mean"))
        g = g[g.n >= MIN_CELLS]
        rows.append(pd.DataFrame({"donor": donor, "state": state, "n": g.n,
                                  "prolif": g.obs - g.exp, "prolif_cc": g.obs_cc - g.exp_cc}))
    return pd.concat(rows).rename_axis(group_col).reset_index()


def main() -> None:
    meta = json.loads((CCV / "atlas_cellcycle_viability.json").read_text())
    emap = pd.read_csv(REV / "regulator_ensg_map.csv")
    assert len(emap) == 617 and emap.regulator_ensg.is_unique

    # ---- census burden, checked against the activation-blunting table
    e = pd.read_csv(ROOT / "data/census/census_master_edges.csv.gz",
                    usecols=["regulator_ensg", "kind", "is_self"])
    e = e[~e.is_self.astype(bool)]
    assert len(e) == 83_489 and int((e.kind == "rev").sum()) == 4_379
    bur = e.groupby("regulator_ensg").agg(n_both=("kind", "size"),
                                          n_rev=("kind", lambda s: int((s == "rev").sum())))
    bur["burden"] = bur.n_rev / bur.n_both
    ab = pd.read_csv(REV / "activation_blunting.per_regulator.csv").merge(emap, on="gene")
    ab = ab.set_index("regulator_ensg")
    chk = bur.join(ab[["n_both", "n_inv", "act_score_Stim48hr"]], rsuffix="_ab", how="inner")
    assert len(chk) == 617 and (chk.n_both == chk.n_both_ab).all() and (chk.n_rev == chk.n_inv).all()

    # ---- recovery from per-perturbation cell counts, every perturbation
    P = pd.read_csv(CCV / "perturbation_counts.csv.gz")
    w = P.pivot_table(index="perturbed_gene", columns=["donor", "state"], values="n_cells")
    rec = {}
    for dn in DONORS:
        r_ntc = w.loc["NTC", (dn, "Stim48hr")] / w.loc["NTC", (dn, "Rest")]
        ok = (w[(dn, "Rest")] >= MIN_CELLS) & (w[(dn, "Stim48hr")] >= MIN_CELLS)
        rec[dn] = np.log2(w[(dn, "Stim48hr")] / w[(dn, "Rest")] / r_ntc).where(ok)
    R = pd.DataFrame(rec)
    recovery = pd.DataFrame({"recovery": R.mean(axis=1), "recovery_sd": R.std(axis=1, ddof=1),
                             "recovery_n_donors": R.notna().sum(axis=1)})
    # depth shift, log2 mean UMI over the control pool's, per state
    u = P.pivot_table(index="perturbed_gene", columns=["donor", "state"], values="mean_umi")
    for st in STATES:
        recovery[f"depth_shift_{st}"] = pd.DataFrame(
            {dn: np.log2(u[(dn, st)] / u.loc["NTC", (dn, st)]) for dn in DONORS}).mean(axis=1)

    # recovery null: non-targeting guides against their own pool
    Gc = pd.read_csv(CCV / "guide_counts.csv.gz")
    gn = Gc[Gc.perturbed_gene == "NTC"].pivot_table(index="guide_id", columns=["donor", "state"],
                                                    values="n_cells")
    nullrec = []
    for dn in DONORS:
        r_ntc = w.loc["NTC", (dn, "Stim48hr")] / w.loc["NTC", (dn, "Rest")]
        ok = (gn[(dn, "Rest")] >= MIN_CELLS) & (gn[(dn, "Stim48hr")] >= MIN_CELLS)
        nullrec.append(np.log2(gn[(dn, "Stim48hr")] / gn[(dn, "Rest")] / r_ntc).where(ok))
    nullrec = pd.concat(nullrec, axis=1).mean(axis=1).dropna()

    # ---- depth-matched proliferation from the per-cell table
    C = pd.read_csv(CCV / "cellcycle_percell.csv.gz",
                    usecols=["donor", "state", "is_ntc", "guide_id", "perturbed_gene", "n_umi",
                             "S_score", "G2M_score", "phase"])
    # the full-atlas scores must reproduce the earlier 160k-cell sample on the cells both scored
    # (matched on donor, state, guide, UMI and genes detected; ambiguous keys dropped both sides)
    Q = pd.read_csv(ROOT / "data/atlas/atlas_qc_percell.csv.gz").rename(
        columns={"condition": "state"})
    key = ["donor", "state", "guide_id", "n_umi", "n_genes"]
    Cn = pd.read_csv(CCV / "cellcycle_percell.csv.gz", usecols=key + ["S_score", "G2M_score", "phase"])
    Mq = Q[~Q.duplicated(key, keep=False)].merge(Cn[~Cn.duplicated(key, keep=False)], on=key,
                                                 suffixes=("_old", "_new"))
    repro = {"n_cells_matched": int(len(Mq)),
             "spearman_S": float(stats.spearmanr(Mq.S_score_old, Mq.S_score_new).statistic),
             "spearman_G2M": float(stats.spearmanr(Mq.G2M_score_old, Mq.G2M_score_new).statistic),
             "phase_agreement": float((Mq.phase_old == Mq.phase_new).mean())}
    assert repro["n_cells_matched"] > 5000 and min(repro["spearman_S"], repro["spearman_G2M"],
                                                   repro["phase_agreement"]) > 0.95, repro
    del Cn, Q, Mq
    C["nonG1"] = (C.phase != "G1").astype(float)
    C["cc_max"] = C[["S_score", "G2M_score"]].max(axis=1)
    PI = depth_matched_index(C, "perturbed_gene", groups=set(C.perturbed_gene) - {"NTC"})
    # naive (not depth-matched) non-G1 shift, kept only to show what depth matching removes
    naive = []
    for (dn, st), d in C.groupby(["donor", "state"]):
        base = d.loc[d.is_ntc, "nonG1"].mean()
        g = d[~d.is_ntc].groupby("perturbed_gene").nonG1.agg(["size", "mean"])
        g = g[g["size"] >= MIN_CELLS]
        naive.append(pd.DataFrame({"state": st, "naive": g["mean"] - base}))
    naive = pd.concat(naive).groupby(["perturbed_gene", "state"]).naive.mean().unstack("state")
    naive.columns = [f"naive_nonG1_shift_{c}" for c in naive.columns]
    prolif = PI.pivot_table(index="perturbed_gene", columns="state", values=["prolif", "prolif_cc"])
    prolif.columns = [f"{a}_{b}" for a, b in prolif.columns]
    NI = depth_matched_index(C[C.is_ntc], "guide_id")
    null_prolif = NI.pivot_table(index="guide_id", columns="state", values="prolif")

    # control-cell sanity against the earlier 160k-cell sample
    ntc = C[C.is_ntc]
    sanity = {st: {"frac_nonG1": float(d.nonG1.mean()),
                   "umi_ratio_nonG1_over_G1": float(d.n_umi[d.nonG1 == 1].median() /
                                                    d.n_umi[d.nonG1 == 0].median())}
              for st, d in ntc.groupby("state")}

    # ---- per-regulator table
    T = bur.join(recovery, how="left").join(prolif, how="left").join(naive, how="left")
    T = T.join(ab[["act_score_Stim48hr"]]).join(emap.set_index("regulator_ensg").gene)
    T["is_cellcycle_signature_gene"] = T.gene.isin(S_G2M)
    T["log10_out_degree"] = np.log10(T.n_both)
    assert len(T) == 617

    # ---- positive controls
    pcs = meta["positive_controls_mapped"]
    pc_tab = {}
    for sym, ens in pcs.items():
        rp = prolif.loc[ens] if ens in prolif.index else None
        pc_tab[sym] = {"prolif_Stim48hr": float(rp["prolif_Stim48hr"]) if rp is not None else None,
                       "recovery": float(recovery.recovery.get(ens, np.nan)),
                       "in_census_regulators": bool(ens in T.index)}
    pc_vals = np.array([v["prolif_Stim48hr"] for v in pc_tab.values() if v["prolif_Stim48hr"] is not None])
    pc_rec = np.array([v["recovery"] for v in pc_tab.values() if np.isfinite(v["recovery"])])
    null48 = null_prolif["Stim48hr"].dropna()

    # ---- association with burden
    y = T.burden.to_numpy(float)
    deg = T.log10_out_degree.to_numpy(float)
    act = T.act_score_Stim48hr.to_numpy(float)
    assoc = {}
    for c in ("recovery", "prolif_Stim48hr", "prolif_Rest", "prolif_cc_Stim48hr"):
        x = T[c].to_numpy(float)
        assoc[c] = {"spearman": spearman(x, y),
                    "partial_out_degree": partial_spearman(x, y, deg),
                    "partial_out_degree_and_activation": partial_spearman(
                        x, y, np.column_stack([deg, act])),
                    "spearman_with_activation_score": spearman(x, act)}
    # all together, on ranks: a binomial model of the counts let one regulator with many edges and
    # an extreme covariate carry the fit (seen on synthetic data), so the joint model is a
    # regression of rank(burden) on the ranks of every covariate, HC3 errors
    M = T.dropna(subset=["recovery", "prolif_Stim48hr", "prolif_Rest", "act_score_Stim48hr"])
    cols = ["log10_out_degree", "act_score_Stim48hr", "recovery", "prolif_Stim48hr", "prolif_Rest"]
    dropped_constant = [c for c in cols if not M[c].std(ddof=1) > 0]   # never in real data
    cols = [c for c in cols if c not in dropped_constant]
    model = rank_model(M, cols, ["log10_out_degree", "act_score_Stim48hr"])
    model["dropped_constant"] = dropped_constant
    # the activation score is not independent of proliferation: its 15 marker genes include
    # BUB3, CHAF1B and DHFR (activation_score_model.npz), and CHAF1B is also a Tirosh S gene.
    # So the joint result is shown with and without it.
    model_no_act = rank_model(M, [c for c in cols if c != "act_score_Stim48hr"], ["log10_out_degree"])
    act_vs_proxy = {c: spearman(M[c].to_numpy(float), M.act_score_Stim48hr.to_numpy(float))
                    for c in ("recovery", "prolif_Stim48hr", "prolif_Rest") if c in M}
    # where do the reversals sit: regulators whose knockdown leaves both proxies inside the
    # non-targeting range, against those below it on either
    lo_rec, lo_pro = nullrec.quantile(0.025), null48.quantile(0.025)
    impaired = (T.recovery < lo_rec) | (T.prolif_Stim48hr < lo_pro)
    scored = T.recovery.notna() & T.prolif_Stim48hr.notna()
    split = {}
    for name, msk in (("within_null_range_both", scored & ~impaired),
                      ("below_null_on_either", scored & impaired),
                      ("not_scored", ~scored)):
        s = T[msk]
        split[name] = {"n_regulators": int(len(s)), "n_reversals": int(s.n_rev.sum()),
                       "n_edges": int(s.n_both.sum()),
                       "pooled_reversal_rate": float(s.n_rev.sum() / s.n_both.sum()) if len(s) else None,
                       "median_burden": float(s.burden.median()) if len(s) else None}
    assert sum(v["n_reversals"] for v in split.values()) == 4_379
    # the continuous version of the index (mean of the larger cell-cycle score, depth-matched)
    # must also detect the positive controls before its association is read
    pc_cc = {sym: float(prolif.loc[ens, "prolif_cc_Stim48hr"]) for sym, ens in pcs.items()
             if ens in prolif.index}
    # sensitivity: drop regulators that are themselves cell-cycle signature genes
    sens = {c: spearman(T.loc[~T.is_cellcycle_signature_gene, c].to_numpy(float),
                        T.loc[~T.is_cellcycle_signature_gene, "burden"].to_numpy(float))
            for c in ("prolif_Stim48hr", "recovery")}

    out = {
        "_what": "reversal burden against viability (recovery) and depth-matched proliferation",
        "min_cells_per_donor_state": MIN_CELLS,
        "control_cell_sanity": sanity,
        "scores_reproduce_160k_sample": repro,
        "control_cell_sanity_prior_sample": meta["prior_160k_sample_for_comparison"],
        "n_regulators": 617,
        "n_with_recovery": int(T.recovery.notna().sum()),
        "n_with_prolif_Stim48hr": int(T.prolif_Stim48hr.notna().sum()),
        "regulators_that_are_signature_genes": sorted(T.gene[T.is_cellcycle_signature_gene]),
        "distribution": {c: {"median": float(T[c].median()), "q05": float(T[c].quantile(0.05)),
                             "q95": float(T[c].quantile(0.95))}
                         for c in ("recovery", "prolif_Stim48hr", "prolif_Rest",
                                   "depth_shift_Rest", "depth_shift_Stim48hr")},
        "null_ntc_guides": {"recovery": {"n_guides": int(len(nullrec)), "sd": float(nullrec.std()),
                                         "q025": float(nullrec.quantile(0.025)),
                                         "q975": float(nullrec.quantile(0.975))},
                            "prolif_Stim48hr": {"n_guides": int(len(null48)), "sd": float(null48.std()),
                                                "q025": float(null48.quantile(0.025)),
                                                "q975": float(null48.quantile(0.975))}},
        "regulators_beyond_null_95": {
            "recovery_low": int((T.recovery < nullrec.quantile(0.025)).sum()),
            "prolif_Stim48hr_low": int((T.prolif_Stim48hr < null48.quantile(0.025)).sum())},
        "positive_controls": pc_tab,
        "positive_control_check": {
            "median_prolif_Stim48hr": float(np.median(pc_vals)) if len(pc_vals) else None,
            "fraction_below_null_median": float((pc_vals < null48.median()).mean()) if len(pc_vals) else None,
            "median_recovery": float(np.median(pc_rec)) if len(pc_rec) else None,
            "regulator_median_prolif_Stim48hr": float(T.prolif_Stim48hr.median())},
        "association_with_burden": assoc,
        "reversals_by_viability_class": split,
        "positive_controls_continuous_index_Stim48hr": pc_cc,
        "null_ntc_guides_continuous_index_Stim48hr": {
            "q025": float(NI.pivot_table(index="guide_id", columns="state",
                                         values="prolif_cc")["Stim48hr"].quantile(0.025)),
            "q975": float(NI.pivot_table(index="guide_id", columns="state",
                                         values="prolif_cc")["Stim48hr"].quantile(0.975))},
        "joint_model_rank_ols": model,
        "joint_model_rank_ols_without_activation_score": model_no_act,
        "activation_score_vs_proxies": act_vs_proxy,
        "_activation_score_note": ("the activation score's 15 marker genes include BUB3, CHAF1B and "
                                   "DHFR; CHAF1B is also a Tirosh S-phase gene. The score partly "
                                   "tracks proliferation, so the two are not independent covariates"),
        "sensitivity_excluding_signature_gene_regulators": sens,
    }
    T.reset_index().to_csv(REV / "proliferation_viability.per_regulator.csv", index=False,
                           float_format="%.6g")
    (REV / "proliferation_viability.json").write_text(json.dumps(out, indent=1, default=float))
    print(json.dumps({k: out[k] for k in ("control_cell_sanity", "positive_control_check",
                                          "null_ntc_guides", "regulators_beyond_null_95")}, indent=1))
    for c, v in assoc.items():
        print(c, {k: (round(v[k]["rho"], 3), f"{v[k]['p']:.1e}") for k in v})
    print("model", json.dumps(model, indent=1))
    print("model without activation score", json.dumps(model_no_act, indent=1))
    print("activation score vs proxies", act_vs_proxy)


if __name__ == "__main__":
    main()
