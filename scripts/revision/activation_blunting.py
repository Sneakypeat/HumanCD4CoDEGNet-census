#!/usr/bin/env python3
"""A2: is sign reversal an activation-blunting artefact? (R2 concern 3, R3 major 5)

The objection, in the reviewer's form. Knocking down ZAP70, VAV1, CARD11, CCNC or a SAGA subunit
should slow or weaken T-cell activation. For a gene that is induced on activation, a knockdown that
blunts activation reads as a negative effect at 48 hours whatever it did at rest. That single
mechanism would reproduce four of our findings without any regulator ever switching sign: reversals
running one way per target, orientation tracking induction strength, burden concentrated in general
transcriptional and signalling machinery, and lost effects keeping the resting sign at 8 hours.

This is the strongest objection in either report and the submission has no control for it.

What already exists, and why it is not enough. The Shapley state decomposition in
`data/decomposition/` measures exactly this quantity, but only for the 8 to 14 regulators
carrying antibody-derived tag data: 100,087 cells, 2,495 targets, 3,497 edges. On that subset the
occupancy contribution was small and not the reversal driver (mean regulator median difference
-0.0046, bootstrap -0.021 to 0.012, permutation p = 0.23). Eight regulators cannot answer a
genome-scale objection, and the reviewer is entitled to the whole census.

This script extends the same question to all 617 census-eligible regulators using the K = 3
activation sub-states carried in the sufficient statistics, which exist for every guide rather than
only for the tagged subset.

Three parts.

1. ACTIVATION SCORE. What the three sub-states are has to be read from the code that built them,
   not inferred, and a first version of this script got it wrong. `scripts/atlas/atlas_decompose.py`
   scores every cell on a cross-fitted activation axis whose sign is set by `stim - rest`, so a
   higher score is more activated; it then cuts that score at the 1/3 and 2/3 quantiles of the
   NON-TARGETING cells of each donor-and-condition separately, and `atlas_extract.py` assigns cells
   with `np.digitize(score, cuts, right=True)`. So:

     k = 0  least activated third, relative to that donor's controls in that condition
     k = 2  most activated third

   and the non-targeting occupancy is one third in each sub-state BY CONSTRUCTION, in every shard.
   (The first version looked for the sub-state whose control occupancy rises from rest to 48 h;
   by construction none does, so its argmax returned noise, [2, 1, 1, 1], and its own assertion
   stopped the run. The assertion is kept in spirit below as a check that the construction holds.)

   That construction makes the score clean. Any departure of a perturbation's occupancy from
   (1/3, 1/3, 1/3) is the perturbation's own effect on activation, measured against controls at
   the same activation scale. The score is o_2 - o_0, the share of its cells in the most activated
   third minus the share in the least, minus the same quantity for the controls. A knockdown that
   blunts activation pushes cells from k = 2 into k = 0 and scores NEGATIVE.

2. ASSOCIATION. The blunting model makes a directional prediction, which we state before testing
   it: a perturbation that blunts activation carries a NEGATIVE score, and should show MORE
   reversals and a HIGHER share of lost-on-activation orientation. So the model predicts a negative
   correlation of score with burden and with the lost share. A positive or null correlation does
   not support it. Out-degree is controlled by partial correlation, because burden tracks degree.

3. THE DECISIVE TEST: HOLDING ACTIVATION FIXED. If reversals are manufactured by cells moving
   between activation sub-states, they disappear once the comparison is made inside one sub-state.
   Effects are therefore recomputed using only the cells in a single sub-state, and the reversal
   rate is compared with the same estimator applied to all sub-states pooled. Because the tertile
   cuts are set separately in each condition, "inside k = 2" means the perturbation's most
   activated cells against the controls' most activated cells, at rest and again at 48 hours.
   That is the fixed activation-state gate the reviewer asks for, applied to the whole census
   rather than to the TCR-proximal edges in S3 Table alone.

   Two cautions are built in. First, the sufficient-statistic estimator is NOT the published
   pipeline: it puts the pooled reversal rate near 20% where the published pipeline gives 5.2%, so
   no absolute rate here is comparable to the manuscript. Only the within-estimator contrast,
   pooled against within-sub-state, is meaningful, and that is the only thing reported. Second, a
   single sub-state holds roughly a third of the cells, so the same z gate admits fewer edges and
   a raw rate comparison would confound the effect with lost power. The within-sub-state gate is
   therefore also re-calibrated to admit the same NUMBER of eligible edges as the pooled analysis,
   and both versions are reported.

Writes activation_blunting.json
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

K_SUBSTATE = 3
K_ACT, K_LOW = 2, 0          # from atlas_decompose.py + atlas_extract.py, see docstring
EPS = 1e-9
DONORS = ("D1", "D2", "D3", "D4")
STATES = ("Rest", "Stim48hr")
Z_PUBLISHED = 2.016420289755535      # Rest padj<0.10 boundary in z, from scripts/se_noise_floor.py


def load_shard(work: Path, donor: str, state: str) -> dict:
    """Sub-state-resolved sufficient statistics for one donor-and-state shard.

    allow_pickle is required because the archive stores string arrays (guide and gene identifiers).
    These .npz files were written by our own pipeline on our own cluster and are not third-party
    input, so unpickling carries no code-execution risk here.
    """
    z = np.load(work / f"{donor}_{state}.sufstat.npz", allow_pickle=True)
    assert str(z["donor"][0]) == donor and str(z["condition"][0]) == state
    scaled = z["scaled_sum"]                     # (guides, K, genes)
    counts = z["counts_by_state"]                # (guides, K)
    assert scaled.shape[1] == K_SUBSTATE and counts.shape == scaled.shape[:2]
    return {"scaled": scaled, "counts": counts.astype(np.int64),
            "guides": z["guides"].astype(str), "guide_gene": z["guide_gene"].astype(str),
            "is_ntc": z["is_ntc_guide"].astype(bool), "genes": z["target_genes"].astype(str)}


def effect_vs_pool(scaled_k: np.ndarray, cells_k: np.ndarray, rows: np.ndarray,
                   pool_sum: np.ndarray, pool_cells: int) -> np.ndarray:
    """log2 ratio of a guide group's per-cell mean to the non-targeting pool's, in one sub-state.

    A zero mean on either side is NOT ESTIMABLE and returns NaN for that gene in that donor. With
    a tiny pseudocount it would return about -30, a number set by the pseudocount and the scale
    of the other side rather than by the data; inside one activation tertile a regulator keeps a
    third of its cells, so such zeros are common on low-expressed targets and a single -30 swamps
    the across-donor mean. `combine` then drops any edge not estimable in all four donors.
    """
    g_sum = scaled_k[rows].sum(axis=0)
    g_cells = int(cells_k[rows].sum())
    if g_cells == 0 or pool_cells <= 0:
        return np.full(scaled_k.shape[1], np.nan)
    with np.errstate(divide="ignore", invalid="ignore"):
        eff = np.log2((g_sum / g_cells) / (pool_sum / pool_cells))
    eff[(g_sum <= 0) | (pool_sum <= 0)] = np.nan
    return eff


def combine(per_donor: list[np.ndarray]) -> tuple[np.ndarray, np.ndarray]:
    """Across-donor mean effect and its standard error; an edge missing a donor is dropped.

    np.stack, never np.vstack. Each element here is a (regulators, genes) matrix; vstack would
    CONCATENATE them into (4 x regulators, genes) and the mean over axis 0 would then average
    every regulator together into one row. A first version did exactly that and was caught only
    because a later step indexed the result in two dimensions.
    """
    M = np.stack(per_donor, axis=0)                  # (donors, ...)
    assert M.shape[0] == len(DONORS), M.shape
    n = np.isfinite(M).sum(axis=0)
    with np.errstate(invalid="ignore"):
        eff = np.nanmean(M, axis=0)
        sd = np.nanstd(M, axis=0, ddof=1)
        se = sd / np.sqrt(np.maximum(n, 1))
    bad = (n < len(per_donor)) | ~np.isfinite(se) | (se <= 0)
    eff[bad] = np.nan
    se[bad] = np.nan
    return eff, se


def spearman(x: np.ndarray, y: np.ndarray) -> tuple[float, float, int]:
    from scipy import stats
    ok = np.isfinite(x) & np.isfinite(y)
    if ok.sum() < 10:
        return float("nan"), float("nan"), int(ok.sum())
    r = stats.spearmanr(x[ok], y[ok])
    return float(r.statistic), float(r.pvalue), int(ok.sum())


def partial_spearman(x: np.ndarray, y: np.ndarray, z: np.ndarray) -> tuple[float, float, int]:
    """Spearman of x and y with z partialled out, by ranking then regressing out the rank of z."""
    from scipy import stats
    ok = np.isfinite(x) & np.isfinite(y) & np.isfinite(z)
    if ok.sum() < 10:
        return float("nan"), float("nan"), int(ok.sum())
    rx, ry, rz = (stats.rankdata(v[ok]) for v in (x, y, z))
    def resid(a):
        A = np.vstack([np.ones_like(rz), rz]).T
        return a - A @ np.linalg.lstsq(A, a, rcond=None)[0]
    r = stats.pearsonr(resid(rx), resid(ry))
    return float(r.statistic), float(r.pvalue), int(ok.sum())


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--work", required=True)
    ap.add_argument("--census", required=True, help="per_regulator_enrichment_all.csv")
    ap.add_argument("--orientation", required=True, help="per-regulator lost/gained counts csv")
    ap.add_argument("--ensg-map", required=True,
                    help="regulator symbol -> ENSG; the sufstats key guides by ENSG, not symbol")
    ap.add_argument("--edges", required=True, help="census_master_edges.csv.gz")
    ap.add_argument("--out", required=True)
    ap.add_argument("--max-regulators", type=int, default=0)
    a = ap.parse_args()

    import pandas as pd

    reg_tab = pd.read_csv(a.census)
    orient = pd.read_csv(a.orientation)
    # The sufficient statistics key every guide's gene by ENSG id. Matching on the symbol finds
    # nothing and every effect comes back NaN, which a first version of this script did.
    ensg = pd.read_csv(a.ensg_map)
    sym2ensg = dict(zip(ensg.gene.astype(str), ensg.regulator_ensg.astype(str)))
    regulators = sorted(reg_tab.gene.astype(str).tolist())
    missing = [g for g in regulators if g not in sym2ensg]
    assert not missing, f"{len(missing)} regulators have no ENSG mapping, e.g. {missing[:5]}"
    if a.max_regulators:
        regulators = regulators[:a.max_regulators]
    print(f"[setup] {len(regulators)} census-eligible regulators", flush=True)

    work = Path(a.work)
    occ: dict = {}            # (donor, state) -> dict(gene -> occupancy vector)
    ntc_occ: dict = {}
    eff_pooled: dict = {}     # state -> list over donors of (regulators, genes)
    eff_sub: dict = {}        # (state, k) -> list over donors
    gene_order_ref = None

    for state in STATES:
        eff_pooled[state] = []
        for k in range(K_SUBSTATE):
            eff_sub[(state, k)] = []

    for donor in DONORS:
        for state in STATES:
            sh = load_shard(work, donor, state)
            genes = sh["genes"]
            if gene_order_ref is None:
                gene_order_ref = genes
            # the shards carry the same genes; order is asserted, never assumed
            assert np.array_equal(genes, gene_order_ref), \
                f"{donor}_{state} target_genes differ from the reference order"

            name_to_rows: dict = {}
            for i, g in enumerate(sh["guide_gene"]):
                name_to_rows.setdefault(g, []).append(i)
            ntc_rows = np.flatnonzero(sh["is_ntc"])

            counts = sh["counts"]
            ntc_counts_k = counts[ntc_rows].sum(axis=0).astype(float)
            ntc_occ[(donor, state)] = ntc_counts_k / ntc_counts_k.sum()

            # pooled and per-sub-state non-targeting pools
            pool_sum_all = sh["scaled"][ntc_rows].sum(axis=(0, 1))
            pool_cells_all = int(counts[ntc_rows].sum())
            pool_sum_k = [sh["scaled"][ntc_rows, k].sum(axis=0) for k in range(K_SUBSTATE)]
            pool_cells_k = [int(counts[ntc_rows, k].sum()) for k in range(K_SUBSTATE)]

            # computed ONCE per shard; inside the regulator loop it would be redone 617 times
            scaled_pooled = sh["scaled"].sum(axis=1)          # (guides, genes)
            counts_pooled = counts.sum(axis=1)                # (guides,)
            scaled_by_k = [np.ascontiguousarray(sh["scaled"][:, k]) for k in range(K_SUBSTATE)]

            E_pool = np.full((len(regulators), len(genes)), np.nan)
            E_k = [np.full((len(regulators), len(genes)), np.nan) for _ in range(K_SUBSTATE)]
            occ_d: dict = {}
            n_found = 0
            for ri, g in enumerate(regulators):
                rows = np.asarray(name_to_rows.get(sym2ensg[g], []), dtype=np.int64)
                n_found += rows.size > 0
                if rows.size == 0:
                    continue
                c = counts[rows].sum(axis=0).astype(float)
                if c.sum() > 0:
                    occ_d[g] = c / c.sum()
                E_pool[ri] = effect_vs_pool(scaled_pooled, counts_pooled,
                                            rows, pool_sum_all, pool_cells_all)
                for k in range(K_SUBSTATE):
                    E_k[k][ri] = effect_vs_pool(scaled_by_k[k], counts[:, k], rows,
                                                pool_sum_k[k], pool_cells_k[k])
            # nearly every census regulator must be found in every shard; a key mismatch shows up
            # here as a collapse, not later as a column of NaNs
            assert n_found >= 0.9 * len(regulators), (
                f"{donor}_{state}: only {n_found}/{len(regulators)} regulators found in the shard")
            occ[(donor, state)] = occ_d
            eff_pooled[state].append(E_pool)
            for k in range(K_SUBSTATE):
                eff_sub[(state, k)].append(E_k[k])
            print(f"  [{donor}_{state}] guides={len(sh['guides'])} genes={len(genes)} "
                  f"ntc_cells={pool_cells_all} per-substate cells={pool_cells_k} "
                  f"regulators found={n_found}/{len(regulators)}", flush=True)
            del sh, scaled_pooled, scaled_by_k

    # ---- the construction must hold: controls sit at one third per sub-state in every shard.
    # If this fails, the sub-states are not what the docstring says and nothing below is valid.
    for key, o in ntc_occ.items():
        assert np.allclose(o, 1.0 / K_SUBSTATE, atol=0.01), (
            f"{key}: non-targeting occupancy {o.round(4).tolist()} is not tertile; the sub-state "
            "definition is not the one read from atlas_decompose.py")
    k_act = K_ACT
    print(f"[activation axis] controls are tertile in all 8 shards; k={K_ACT} most activated, "
          f"k={K_LOW} least", flush=True)

    # ---- activation score per regulator: (o_high - o_low) minus the controls' (o_high - o_low)
    rows_out = []
    for g in regulators:
        rec = {"gene": g}
        for state in STATES:
            vals = []
            for donor in DONORS:
                o = occ.get((donor, state), {}).get(g)
                if o is None:
                    continue
                c = ntc_occ[(donor, state)]
                vals.append(float((o[K_ACT] - o[K_LOW]) - (c[K_ACT] - c[K_LOW])))
            if vals:
                rec[f"act_score_{state}"] = float(np.mean(vals))
                rec[f"act_score_{state}_sd"] = float(np.std(vals, ddof=1)) if len(vals) > 1 else np.nan
                rec[f"act_score_{state}_n_donors"] = len(vals)
        rows_out.append(rec)
    A = pd.DataFrame(rows_out)

    M = A.merge(reg_tab[["gene", "n_both", "n_inv", "rate"]], on="gene", how="left")
    M = M.merge(orient, on="gene", how="left")
    M["burden"] = M.rate
    n_scored = int(M.act_score_Stim48hr.notna().sum())
    assert n_scored >= 0.9 * len(regulators), (
        f"only {n_scored}/{len(regulators)} regulators received an activation score")

    out: dict = {
        "_what": "does each perturbation's effect on activation explain its reversal burden?",
        "_prediction": ("blunting predicts a NEGATIVE correlation of activation score with burden "
                        "and with the lost-on-activation share; a positive or null correlation "
                        "does not support it"),
        "_estimator_warning": ("reversal rates below come from the sufficient-statistic estimator, "
                               "not the published pipeline; only pooled-vs-within-sub-state "
                               "contrasts are interpretable, never the absolute rates"),
        "activated_substate_index": k_act,
        "least_activated_substate_index": K_LOW,
        "_substate_definition": ("tertiles of a cross-fitted activation score, cut on each "
                                 "donor-and-condition's own non-targeting cells; controls are 1/3 "
                                 "per sub-state by construction (asserted)"),
        "_score_definition": "(o_high - o_low) for the perturbation minus the same for controls",
        "n_regulators_scored": int(M.act_score_Stim48hr.notna().sum()),
        "activation_score_distribution": {
            "Stim48hr": {"mean": float(M.act_score_Stim48hr.mean()),
                         "sd": float(M.act_score_Stim48hr.std(ddof=1)),
                         "min": float(M.act_score_Stim48hr.min()),
                         "max": float(M.act_score_Stim48hr.max())},
            "Rest": {"mean": float(M.act_score_Rest.mean()),
                     "sd": float(M.act_score_Rest.std(ddof=1))}},
        "association": {},
    }
    for score_col in ("act_score_Stim48hr", "act_score_Rest"):
        for y_col, label in (("burden", "reversal burden"),
                             ("frac_lost", "lost-on-activation share")):
            if y_col not in M:
                continue
            r, p, n = spearman(M[score_col].to_numpy(float), M[y_col].to_numpy(float))
            pr, pp, pn = partial_spearman(M[score_col].to_numpy(float),
                                          M[y_col].to_numpy(float),
                                          M["n_both"].to_numpy(float))
            out["association"][f"{score_col}__{y_col}"] = {
                "_y": label, "spearman_rho": r, "p": p, "n": n,
                "partial_on_out_degree_rho": pr, "partial_p": pp, "partial_n": pn,
                "supports_blunting": bool(np.isfinite(r) and r < 0 and p < 0.05)}

    # ---- the decisive test: reversals with activation held fixed
    def rates(effs: dict, ses: dict, z_thr: float) -> dict:
        zr = effs["Rest"] / ses["Rest"]
        zs = effs["Stim48hr"] / ses["Stim48hr"]
        ok = np.isfinite(zr) & np.isfinite(zs)
        elig = ok & (np.abs(zr) >= z_thr) & (np.abs(zs) >= z_thr)
        rev = elig & (np.sign(effs["Rest"]) != np.sign(effs["Stim48hr"]))
        return {"z": float(z_thr), "tested": int(ok.sum()), "both_significant": int(elig.sum()),
                "reversing": int(rev.sum()),
                "reversal_rate": float(rev.sum() / elig.sum()) if elig.sum() else float("nan"),
                "_elig": elig, "_rev": rev}

    # ---- the published census edges, mapped into the effect matrices
    # The estimator's own reversal calls differ from the census (it is not the published
    # pipeline), so the question the reviewer actually asked is answered on the CENSUS edges:
    # does a published reversal keep opposite signs when both endpoints are re-estimated inside
    # one activation tertile? Published stable edges are the control: they should keep the SAME
    # sign, and any loss of sign agreement they show is the price of the smaller cell count.
    E = pd.read_csv(a.edges, usecols=["regulator", "target_ensg", "kind", "is_self"])
    E = E[~E.is_self.astype(bool) & E.regulator.isin(regulators)]
    reg_ix = {g: i for i, g in enumerate(regulators)}
    gene_ix = {g: i for i, g in enumerate(gene_order_ref)}
    E = E[E.target_ensg.isin(gene_ix)].copy()
    E["ri"] = E.regulator.map(reg_ix).astype(int)
    E["gi"] = E.target_ensg.map(gene_ix).astype(int)
    n_rev_census = int((E.kind == "rev").sum())
    print(f"[census edges] {len(E)} mapped, {n_rev_census} reversals", flush=True)

    def census_signs(eff2: dict, se2: dict) -> dict:
        er = eff2["Rest"][E.ri.to_numpy(), E.gi.to_numpy()]
        es = eff2["Stim48hr"][E.ri.to_numpy(), E.gi.to_numpy()]
        sr = se2["Rest"][E.ri.to_numpy(), E.gi.to_numpy()]
        ss = se2["Stim48hr"][E.ri.to_numpy(), E.gi.to_numpy()]
        fin = np.isfinite(er) & np.isfinite(es)
        opp = fin & (np.sign(er) != np.sign(es))
        sig = fin & (np.abs(er / sr) >= Z_PUBLISHED) & (np.abs(es / ss) >= Z_PUBLISHED)
        res = {}
        for kind in ("rev", "stable"):
            m = (E.kind == kind).to_numpy()
            n_fin = int((m & fin).sum())
            if kind == "rev":
                keep = int((m & opp).sum())
                keep_sig = int((m & opp & sig).sum())
            else:
                keep = int((m & fin & ~opp).sum())
                keep_sig = int((m & fin & ~opp & sig).sum())
            res[kind] = {"n_estimable": n_fin,
                         "sign_pattern_kept": keep,
                         "fraction_kept": float(keep / n_fin) if n_fin else float("nan"),
                         "kept_and_both_significant": keep_sig}
        return res

    pooled_eff, pooled_se = {}, {}
    pooled_eff2, pooled_se2 = {}, {}
    for state in STATES:
        e, s = combine(eff_pooled[state])
        pooled_eff2[state], pooled_se2[state] = e, s
        pooled_eff[state], pooled_se[state] = e.ravel(), s.ravel()
    out["census_edges_pooled"] = census_signs(pooled_eff2, pooled_se2)
    cp = out["census_edges_pooled"]
    print(f"[census, pooled] reversals keep opposite signs {cp['rev']['fraction_kept']:.3f}; "
          f"stable keep same sign {cp['stable']['fraction_kept']:.3f}", flush=True)
    base = rates(pooled_eff, pooled_se, Z_PUBLISHED)
    out["pooled_all_substates"] = {k: v for k, v in base.items() if not k.startswith("_")}
    print(f"[pooled] {base['both_significant']} eligible, {base['reversing']} reversing "
          f"({base['reversal_rate']:.4f})", flush=True)

    out["within_substate"] = {}
    for k in range(K_SUBSTATE):
        ke, ks, ke2, ks2 = {}, {}, {}, {}
        for state in STATES:
            e, s = combine(eff_sub[(state, k)])
            ke2[state], ks2[state] = e, s
            ke[state], ks[state] = e.ravel(), s.ravel()
        cs = census_signs(ke2, ks2)
        same_z = rates(ke, ks, Z_PUBLISHED)
        # re-gate so the eligible set is the same SIZE as the pooled one, removing the power
        # difference from the comparison
        lo, hi, target = 0.5, 12.0, base["both_significant"]
        for _ in range(40):
            mid = 0.5 * (lo + hi)
            if rates(ke, ks, mid)["both_significant"] > target:
                lo = mid
            else:
                hi = mid
        matched = rates(ke, ks, 0.5 * (lo + hi))
        retained = int((base["_rev"] & same_z["_rev"]).sum())
        out["within_substate"][f"k{k}"] = {
            "is_activated_substate": k == k_act,
            "same_z_gate": {kk: v for kk, v in same_z.items() if not kk.startswith("_")},
            "size_matched_gate": {kk: v for kk, v in matched.items() if not kk.startswith("_")},
            "pooled_reversals_still_reversing_here": retained,
            "pooled_reversals_total": int(base["_rev"].sum()),
            "retention_fraction": float(retained / max(int(base["_rev"].sum()), 1)),
            "census_edges": cs,
        }
        print(f"[k{k}{' ACTIVATED' if k == k_act else ''}] same-z: "
              f"{same_z['both_significant']} eligible, rate {same_z['reversal_rate']:.4f}; "
              f"size-matched z={matched['z']:.2f} rate {matched['reversal_rate']:.4f}; "
              f"retains {retained}/{int(base['_rev'].sum())} pooled reversals", flush=True)
        print(f"     census reversals keep opposite signs {cs['rev']['fraction_kept']:.3f} "
              f"(n={cs['rev']['n_estimable']}); census stable keep same sign "
              f"{cs['stable']['fraction_kept']:.3f} (n={cs['stable']['n_estimable']})", flush=True)

    M.to_csv(Path(a.out).with_suffix(".per_regulator.csv"), index=False)
    Path(a.out).write_text(json.dumps(out, indent=1))
    print(f"\nwrote {a.out}")
    for key, v in out["association"].items():
        print(f"  {key}: rho={v['spearman_rho']:.4f} p={v['p']:.3g} "
              f"(partial on degree {v['partial_on_out_degree_rho']:.4f}, p={v['partial_p']:.3g}) "
              f"supports blunting: {v['supports_blunting']}")


if __name__ == "__main__":
    main()
