#!/usr/bin/env python3
"""R3.7: calibrate the detection/intensity decomposition against matched technical controls,
and report donor- and guide-level uncertainty.

Reviewer 3 (Major 7): the 89.2% "both components follow the orientation" is algebraically tied
to the oriented total (the two components sum to it), the 1,899-edge subset is selected, and
calibration should use expression- and detection-matched technical controls with donor- and
guide-level uncertainty.

Everything is read from the sealed v5.1 bundle (fig4_production_v5_1.load_production_bundle
runs its full SHA-256 and custody chain first). Steps:

 0. Rerun the published statistic with its own code, fig4_presentation_v5_1.panel_alignment_null,
    and assert 1,694/1,899 (89.2%), 656/3,905 (16.8%), 92 of 98 regulators. Re-derive the
    envelope classes 641/281/385/592 and the CAL q95 envelopes from the CAL_REVERSAL rows.
 1. Detection- and expression-matched envelopes. The published envelopes are one global q95
    over all 1,726 CAL pseudo-perturbations. Here each reversal gets its own q95 from the k CAL
    pseudo-perturbations nearest to it in reference detection and expression (rank scale);
    k = 200 primary, 100 and 400 as sensitivity; 3 x 3 detection-by-expression bins as a
    second construction.
 2. Orientation agreement conditional on the total. Because detection + intensity = total, a
    large positive total makes "both positive" likely whatever the biology. Controls carry no
    orientation of their own (CAL pseudo-perturbations and regulator-matched stable edges are
    oriented by a parent reversal), so each control is read on |total| with agreement defined
    as both components sharing the sign of its total. Reversals are compared with controls in
    the same |total| bin and detection tertile (direct standardisation).
 3. Donor level: the same agreement and dominant-component calls per donor (unit effects).
 4. Guide level: the same calls from each physical guide separately, and their agreement.

Output: data/revision/decomposition_calibration.json, decomposition_calibration_strata.tsv

A12 (--clustered). The published control interval resamples control rows within strata, but
control rows are not independent: every CAL row of a regulator comes from that regulator's one
pseudo-guide pair (two non-targeting guides fixed before outcomes, cal_pseudo_pairs_v5_1.tsv),
so its rows across targets share the same guides and cells. With --clustered the script reruns
everything above, asserts that the stored JSON reproduces exactly, and adds (written to
decomposition_calibration_clustered.json; the original files are not rewritten):
  * the denominators: 1,899 retained reversals, those with a positive oriented total, those in
    strata with at least MIN_CTRL controls, and the reversals left out;
  * the control interval from a cluster bootstrap over pseudo-guide pairs (technical controls)
    or regulators (regulator-matched stable edges), reversal stratum sizes held fixed as in the
    published design;
  * a joint bootstrap over regulators, carrying each regulator's reversals and its control rows
    together, for the observed rate, the expected rate and their difference;
  * a sensitivity for the reuse of non-targeting guides across pairs (135 guides fill the 298
    guide slots of 149 pairs, so pairs are linked into one large component and cannot be
    resampled as independent blocks): a product-weight bootstrap over guides.
The cluster bootstraps use the published seed and draw count (SEED, N_BOOT) through a fresh
generator per interval, so the published draws are unchanged.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts/response_shape"))
sys.path[:0] = [str(ROOT / "scripts"), str(ROOT / "scripts/analysis")]
import fig4_presentation_v5_1 as FP  # noqa: E402  published alignment statistic, unmodified
P = FP.P                             # frozen hash-pinned builder

OUT = ROOT / "data/revision"
EST = "ESTIMATED_CONTINUOUS_COMPONENTS"
SEED = 20261124
N_BOOT = 2000
T_BINS = [0.0, 0.1, 0.2, 0.3, 0.5, 0.75, 1.0, np.inf]
MIN_CTRL = 20
rng = np.random.default_rng(SEED)


def q95(x: np.ndarray) -> float:
    return float(np.quantile(np.abs(x), 0.95, method="linear"))   # HF7, as the frozen envelopes


def classes(det: pd.Series, inten: pd.Series, tdet, tint) -> dict:
    d, i = det.abs() > tdet, inten.abs() > tint
    return {"detection_only": int((d & ~i).sum()), "intensity_only": int((i & ~d).sum()),
            "both": int((d & i).sum()), "neither": int((~d & ~i).sum())}


def rankz(v: pd.Series, ref: pd.Series) -> np.ndarray:
    """Position of v on the empirical distribution of ref, in [0, 1]."""
    s = np.sort(ref.to_numpy())
    return np.searchsorted(s, v.to_numpy(), side="right") / len(s)


def cluster_ci(df: pd.DataFrame, col: str) -> list[float]:
    g = df.groupby("regulator_ensg")[col].agg(["sum", "size"])
    s, n = g["sum"].to_numpy(float), g["size"].to_numpy(float)
    pick = rng.integers(0, len(g), size=(N_BOOT, len(g)))
    return [round(float(x), 4) for x in np.percentile(s[pick].sum(1) / n[pick].sum(1), [2.5, 97.5])]


def row_boot_expected(size_rev: pd.Series, Cg: dict, rng: np.random.Generator) -> list[float]:
    """The published control interval, moved out of main() unchanged (same draws, same order):
    control rows resampled with replacement within each stratum, reversal stratum sizes fixed.
    It treats control rows as independent, which they are not (A12); kept so the published
    interval reproduces and as the naive comparator."""
    bexp = []
    for _ in range(N_BOOT):
        num = 0.0
        for s, n_rev in size_rev.items():
            a = Cg[s]
            num += n_rev * rng.choice(a, len(a)).mean()
        bexp.append(num / size_rev.sum())
    return bexp


def boot_weights(n_clusters: int, rng: np.random.Generator) -> np.ndarray:
    """N_BOOT x n_clusters multinomial counts: clusters drawn with replacement, as cluster_ci
    draws regulators."""
    pick = rng.integers(0, n_clusters, size=(N_BOOT, n_clusters))
    return np.stack([np.bincount(p, minlength=n_clusters) for p in pick]).astype(float)


def guide_product_weights(guide_a: np.ndarray, guide_b: np.ndarray, rng: np.random.Generator) -> np.ndarray:
    """N_BOOT x n_pairs weights for pseudo-guide pairs that reuse non-targeting guides: draw the
    distinct guides with replacement (counts c_g) and weight each pair by c_A x c_B, the
    product-weight bootstrap for crossed factors (Owen 2007; Owen and Eckles 2012), which is
    mildly conservative."""
    codes, uniq = pd.factorize(np.concatenate([guide_a, guide_b]))
    c = boot_weights(len(uniq), rng)
    return c[:, codes[:len(guide_a)]] * c[:, codes[len(guide_a):]]


def stratum_counts(cluster: pd.Series, stratum: pd.MultiIndex, agree: np.ndarray,
                   clusters: pd.Index, strata: pd.MultiIndex) -> tuple[np.ndarray, np.ndarray]:
    """Agreeing rows K and all rows N, clusters x strata; rows outside `strata` are ignored."""
    ci, si = clusters.get_indexer(cluster), strata.get_indexer(stratum)
    keep = si >= 0
    assert (ci[keep] >= 0).all(), "a row's cluster is missing from the cluster index"
    K, N = np.zeros((len(clusters), len(strata))), np.zeros((len(clusters), len(strata)))
    np.add.at(K, (ci[keep], si[keep]), np.asarray(agree, float)[keep])
    np.add.at(N, (ci[keep], si[keep]), 1.0)
    return K, N


def standardised_expected(WK: np.ndarray, WN: np.ndarray, n_rev: np.ndarray) -> np.ndarray:
    """Control agreement standardised to the reversal stratum sizes: sum_s n_rev_s x rate_s /
    sum_s n_rev_s. Inputs are (replicates x strata) or (strata,). NaN for a replicate in which
    a stratum carrying reversals has no control rows (counted and reported, never filled)."""
    n_rev = np.broadcast_to(n_rev, WK.shape)
    with np.errstate(invalid="ignore", divide="ignore"):
        rate = WK / WN
    bad = ((n_rev > 0) & (WN == 0)).any(axis=-1)
    val = np.where(n_rev > 0, n_rev * np.where(WN > 0, rate, 0.0), 0.0).sum(-1) / n_rev.sum(-1)
    return np.where(bad, np.nan, val)


def _ci(x: np.ndarray) -> list[float]:
    x = np.asarray(x, float)
    return [round(float(v), 4) for v in np.percentile(x[np.isfinite(x)], [2.5, 97.5])]


MIN_VALID_SHARE = 0.95   # a cluster interval needs at least this share of usable replicates


def clustered_agreement(Rf: pd.DataFrame, Cf: pd.DataFrame, cov: pd.DataFrame, rev_key: pd.Series,
                        ctrl_key: pd.Series, bexp: list[float], pair_guides: pd.DataFrame | None) -> dict:
    """A12 intervals for the agreement comparison over the covered strata (cov.index).

    rev_key and ctrl_key give each reversal row and control row a cluster label in one key
    space: the pseudo-guide pair for technical controls (a reversal takes the pair of its
    regulator, so the two regulators that share one pair form one cluster) and the regulator
    for regulator-matched stable edges.

      control_only  resample control clusters; reversal stratum sizes fixed, as in the
                    published row bootstrap, so the two intervals are directly comparable
      joint         resample the clusters of both arms together; gives the observed rate,
                    the expected rate and their difference (excess) under one draw
      guide_product technical controls only: product weights over the reused guides"""
    strata = cov.index
    n_rev = cov.size_rev.to_numpy(float)
    r_st = pd.MultiIndex.from_arrays([Rf.tbin, Rf.dbin])
    c_st = pd.MultiIndex.from_arrays([Cf.tbin, Cf.dbin])
    ctrl_clusters = pd.Index(pd.unique(ctrl_key[c_st.isin(strata)]))
    Kc, Nc = stratum_counts(ctrl_key, c_st, Cf.agree.to_numpy(), ctrl_clusters, strata)
    point = float(standardised_expected(Kc.sum(0), Nc.sum(0), n_rev))
    out: dict = {"expected_point": round(point, 4), "n_boot": N_BOOT,
                 "row_bootstrap_published": {"ci": _ci(bexp), "se": round(float(np.std(bexp, ddof=1)), 5)}}

    W = boot_weights(len(ctrl_clusters), np.random.default_rng(SEED))
    e = standardised_expected(W @ Kc, W @ Nc, n_rev)
    valid = int(np.isfinite(e).sum())
    assert valid >= MIN_VALID_SHARE * N_BOOT, f"control cluster bootstrap: only {valid} usable replicates"
    out["control_only_cluster_bootstrap"] = {
        "n_clusters": len(ctrl_clusters), "n_valid_replicates": valid, "ci": _ci(e),
        "se": round(float(np.nanstd(e, ddof=1)), 5),
        "se_ratio_vs_row_bootstrap": round(float(np.nanstd(e, ddof=1) / np.std(bexp, ddof=1)), 3)}

    if pair_guides is not None:
        g = pair_guides.reindex(ctrl_clusters)
        assert g.notna().all().all()
        rng_g = np.random.default_rng(SEED)
        Wg = guide_product_weights(g.cal_guide_A.to_numpy(), g.cal_guide_B.to_numpy(), rng_g)
        e = standardised_expected(Wg @ Kc, Wg @ Nc, n_rev)
        valid = int(np.isfinite(e).sum())
        assert valid >= MIN_VALID_SHARE * N_BOOT, f"guide product bootstrap: only {valid} usable replicates"
        # excess under the guide weights: the reversal arm resampled by its own clusters with the
        # next draws of the same generator, independently of the control arm. This ignores the
        # positive covariance of the two arms through shared regulators, so it is conservative.
        rev_clusters = pd.Index(pd.unique(rev_key[r_st.isin(strata)]))
        Kr1, Nr1 = stratum_counts(rev_key, r_st, Rf.agree.to_numpy(), rev_clusters, strata)
        Wr = boot_weights(len(rev_clusters), rng_g)
        obs_g = (Wr @ Kr1).sum(1) / (Wr @ Nr1).sum(1)
        exc_g = obs_g - e
        out["control_only_guide_product_bootstrap"] = {
            "n_guides": int(pd.unique(np.concatenate([g.cal_guide_A, g.cal_guide_B])).size),
            "n_valid_replicates": valid, "ci": _ci(e), "se": round(float(np.nanstd(e, ddof=1)), 5),
            "se_ratio_vs_row_bootstrap": round(float(np.nanstd(e, ddof=1) / np.std(bexp, ddof=1)), 3),
            "excess_ci_with_reversals_resampled_independently": _ci(exc_g),
            "share_of_replicates_excess_at_most_0": round(float((exc_g[np.isfinite(exc_g)] <= 0).mean()), 4)}

    in_cov = r_st.isin(strata)
    keys = pd.Index(pd.unique(pd.concat([rev_key[in_cov], ctrl_key[c_st.isin(strata)]])))
    Kr, Nr = stratum_counts(rev_key, r_st, Rf.agree.to_numpy(), keys, strata)
    Kc2, Nc2 = stratum_counts(ctrl_key, c_st, Cf.agree.to_numpy(), keys, strata)
    assert np.array_equal(Nr.sum(0), n_rev)
    W = boot_weights(len(keys), np.random.default_rng(SEED))
    WNr = W @ Nr
    obs = (W @ Kr).sum(1) / WNr.sum(1)
    exp = standardised_expected(W @ Kc2, W @ Nc2, WNr)
    exc = obs - exp
    valid = int(np.isfinite(exc).sum())
    assert valid >= MIN_VALID_SHARE * N_BOOT, f"joint cluster bootstrap: only {valid} usable replicates"
    out["joint_cluster_bootstrap"] = {
        "n_clusters": len(keys), "n_clusters_with_reversals": int((Nr.sum(1) > 0).sum()),
        "n_valid_replicates": valid,
        "observed_ci": _ci(obs[np.isfinite(exc)]), "expected_ci": _ci(exp), "excess_ci": _ci(exc),
        "share_of_replicates_excess_at_most_0": round(float((exc[np.isfinite(exc)] <= 0).mean()), 4)}
    return out


def main(clustered: bool = False) -> None:
    bundle = P.load_production_bundle()
    S = bundle.edge_summary.copy()

    # ---- 0. rerun the published statistic and pin every number this builds on ----
    fig, ax = plt.subplots()
    pub = FP.panel_alignment_null(ax, bundle)
    plt.close(fig)
    assert pub["reversals"]["edges"] == 1899 and round(pub["reversals"]["pooled"] * 1899) == 1694
    assert pub["matched stable"]["edges"] == 3905 and round(pub["matched stable"]["pooled"] * 3905) == 656
    assert pub["regulators_higher_for_reversals"] == {"count": 92, "of": 98}
    rev_mask = S.analysis_role.eq("REVERSAL") & S.analysis_status.eq(EST)
    R = S[rev_mask].copy()
    assert len(R) == 1899
    env = bundle.cal_envelopes.set_index(["metric", "scope", "condition"]).absolute_q95
    T_DET = env[("detection_component", "cross_condition", "delta")]
    T_INT = env[("positive_intensity_component", "cross_condition", "delta")]
    CAL = S[S.analysis_role.eq("CAL_REVERSAL") & S.summary_status.eq(EST)].copy()
    assert len(CAL) == 1726
    for m, t in (("detection_component", T_DET), ("positive_intensity_component", T_INT),
                 ("total_effect", env[("total_effect", "cross_condition", "delta")])):
        assert abs(q95(CAL[f"delta__{m}"]) - t) < 1e-12, m      # envelopes come from these rows
    glob = classes(R.delta__detection_component, R.delta__positive_intensity_component, T_DET, T_INT)
    assert glob == {"detection_only": 641, "intensity_only": 281, "both": 385, "neither": 592}, glob
    out: dict = {"_what": "R3.7 calibration of the detection/intensity decomposition",
                 "published_reproduced": {"reversal_alignment": "1694/1899", "stable_alignment": "656/3905",
                                          "regulators_higher": "92/98", "envelope_classes_global": glob}}

    for F in (R, CAL, S):
        F["ref_det"] = F[["Rest__p_ref", "Stim48hr__p_ref"]].mean(axis=1)
        F["ref_expr"] = F[["Rest__mu_ref", "Stim48hr__mu_ref"]].mean(axis=1)
    R["ref_det"], R["ref_expr"] = S.loc[R.index, "ref_det"], S.loc[R.index, "ref_expr"]

    # ---- 1. detection- and expression-matched envelopes ----
    cd, ce = rankz(CAL.ref_det, CAL.ref_det), rankz(CAL.ref_expr, CAL.ref_expr)
    rd, re_ = rankz(R.ref_det, CAL.ref_det), rankz(R.ref_expr, CAL.ref_expr)
    cdet, cint = CAL.delta__detection_component.to_numpy(), CAL.delta__positive_intensity_component.to_numpy()
    out["matched_envelopes"] = {}
    for k in (100, 200, 400):
        dist = (rd[:, None] - cd[None, :]) ** 2 + (re_[:, None] - ce[None, :]) ** 2
        nn = np.argpartition(dist, k, axis=1)[:, :k]
        tdet = np.array([q95(cdet[i]) for i in nn])
        tint = np.array([q95(cint[i]) for i in nn])
        cls = classes(R.delta__detection_component, R.delta__positive_intensity_component, tdet, tint)
        out["matched_envelopes"][f"knn_k{k}"] = {
            **cls, "exceed_at_least_one": cls["detection_only"] + cls["intensity_only"] + cls["both"],
            "median_detection_envelope": float(np.median(tdet)), "median_intensity_envelope": float(np.median(tint)),
            "detection_envelope_range": [float(tdet.min()), float(tdet.max())],
            "intensity_envelope_range": [float(tint.min()), float(tint.max())]}
    bd = pd.qcut(CAL.ref_det, 3, labels=False, retbins=True)[1]
    be = pd.qcut(CAL.ref_expr, 3, labels=False, retbins=True)[1]
    bd[0], be[0], bd[-1], be[-1] = -np.inf, -np.inf, np.inf, np.inf
    CAL["cell"] = pd.cut(CAL.ref_det, bd, labels=False).astype(str) + "_" + pd.cut(CAL.ref_expr, be, labels=False).astype(str)
    R["cell"] = pd.cut(R.ref_det, bd, labels=False).astype(str) + "_" + pd.cut(R.ref_expr, be, labels=False).astype(str)
    cell_env = CAL.groupby("cell").agg(n=("cell", "size"),
                                       tdet=("delta__detection_component", q95),
                                       tint=("delta__positive_intensity_component", q95))
    tdet = R.cell.map(cell_env.tdet).to_numpy()
    tint = R.cell.map(cell_env.tint).to_numpy()
    assert np.isfinite(tdet).all() and np.isfinite(tint).all()
    cls = classes(R.delta__detection_component, R.delta__positive_intensity_component, tdet, tint)
    out["matched_envelopes"]["bins_3x3"] = {**cls, "exceed_at_least_one": len(R) - cls["neither"],
                                            "min_cal_per_cell": int(cell_env.n.min())}
    out["matched_envelopes"]["global_published"] = {**glob, "exceed_at_least_one": 1307,
                                                    "detection_envelope": T_DET, "intensity_envelope": T_INT}

    # ---- 2. orientation agreement conditional on the total ----
    det_t = pd.qcut(R.ref_det, 3, labels=False, retbins=True)[1]
    det_t[0], det_t[-1] = -np.inf, np.inf

    def frame(F: pd.DataFrame, oriented: bool) -> pd.DataFrame:
        t = F.oriented_delta__total_effect
        d, i = F.oriented_delta__detection_component, F.oriented_delta__positive_intensity_component
        if oriented:   # reversals: the published definition (both components positive)
            agree = (d > 0) & (i > 0)
        else:          # controls: both components share the sign of their own total
            agree = (np.sign(d) == np.sign(t)) & (np.sign(i) == np.sign(t)) & (t != 0)
        return pd.DataFrame({"regulator_ensg": F.regulator_ensg, "absT": t.abs(), "T": t,
                             "agree": agree.astype(int),
                             "tbin": pd.cut(t.abs(), T_BINS, labels=False, right=False),
                             "dbin": pd.cut(F.ref_det, det_t, labels=False)})

    Rf = frame(R, True)
    n_nonpos = int((R.oriented_delta__total_effect <= 0).sum())
    Rf = Rf[R.oriented_delta__total_effect > 0]
    controls = {
        "technical_CAL": S[S.analysis_role.isin(["CAL_REVERSAL", "CAL_STABLE"]) & S.summary_status.eq(EST)],
        "regulator_matched_stable": S[S.analysis_role.eq("REGULATOR_MATCHED_STABLE") & S.summary_status.eq(EST)],
    }
    out["agreement_conditional_on_total"] = {"reversals_with_nonpositive_total_excluded": n_nonpos,
                                             "t_bins": [str(b) for b in T_BINS], "min_controls_per_stratum": MIN_CTRL}
    if clustered:   # A12: pseudo-guide pair of every regulator, from the hash-validated CAL map
        assert P.sha256_file(P.DEFAULT_CAL_MAP) == bundle.manifest["cal_map_sha256"]
        cmap = pd.read_csv(P.DEFAULT_CAL_MAP, sep="\t").set_index("regulator_ensg")
        assert cmap.index.is_unique and len(cmap) == 149
        reg2pair = cmap.apply(lambda r: "|".join(sorted((r.cal_guide_A, r.cal_guide_B))), axis=1)
        pair_guides = cmap.assign(pair=reg2pair).drop_duplicates("pair").set_index("pair")[["cal_guide_A", "cal_guide_B"]]
        clus: dict = {}
    strata_rows = []
    for name, Cdf in controls.items():
        Cf = frame(Cdf, False)
        rc = Rf.groupby(["tbin", "dbin"]).agree.agg(["sum", "size"])
        cc = Cf.groupby(["tbin", "dbin"]).agree.agg(["sum", "size"])
        j = rc.join(cc, lsuffix="_rev", rsuffix="_ctrl", how="left").fillna(0)
        ok = j.size_ctrl >= MIN_CTRL
        cov = j[ok]
        obs = cov.sum_rev.sum() / cov.size_rev.sum()
        exp = (cov.size_rev * cov.sum_ctrl / cov.size_ctrl).sum() / cov.size_rev.sum()
        # bootstrap the expected rate over control edges within strata (controls are the noisy arm)
        Cg = {s: g.agree.to_numpy() for s, g in Cf.groupby(["tbin", "dbin"])}
        bexp = row_boot_expected(cov.size_rev, Cg, rng)
        per_t = []
        for tb in sorted(Rf.tbin.dropna().unique()):
            r_ = Rf[Rf.tbin == tb]
            c_ = Cf[Cf.tbin == tb]
            per_t.append({"abs_total_bin": f"[{T_BINS[int(tb)]}, {T_BINS[int(tb) + 1]})", "rev_n": int(len(r_)),
                          "rev_agree": round(float(r_.agree.mean()), 4), "ctrl_n": int(len(c_)),
                          "ctrl_agree": round(float(c_.agree.mean()), 4) if len(c_) else None})
            strata_rows.append({"control": name, **per_t[-1]})
        out["agreement_conditional_on_total"][name] = {
            "reversals_in_covered_strata": int(cov.size_rev.sum()), "reversals_total": int(len(Rf)),
            "observed_reversal_agreement": round(float(obs), 4),
            "observed_ci_regulator_cluster": cluster_ci(Rf[Rf.set_index(["tbin", "dbin"]).index.isin(cov.index)], "agree"),
            "expected_from_controls_same_total_and_detection": round(float(exp), 4),
            "expected_ci_control_bootstrap": [round(float(x), 4) for x in np.percentile(bexp, [2.5, 97.5])],
            "excess": round(float(obs - exp), 4),
            "control_unconditional_agreement_signed_on_total": round(float(Cf.agree.mean()), 4),
            "per_abs_total_bin": per_t,
        }
        if clustered:
            if name == "technical_CAL":
                rk, ck, pg = Rf.regulator_ensg.map(reg2pair), Cf.regulator_ensg.map(reg2pair), pair_guides
            else:
                rk, ck, pg = Rf.regulator_ensg, Cf.regulator_ensg, None
            assert rk.notna().all() and ck.notna().all(), f"{name}: a row has no cluster"
            in_cov = Rf.set_index(["tbin", "dbin"]).index.isin(cov.index)
            unc = Rf[~in_cov]
            c_all = Cf.groupby(["tbin", "dbin"]).size()
            c_info = clustered_agreement(Rf, Cf, cov, rk, ck, bexp, pg)
            assert abs(c_info["expected_point"] - round(float(exp), 4)) < 1e-12
            clus[name] = {
                "denominators": {
                    "retained_reversals": int(len(R)), "excluded_nonpositive_oriented_total": n_nonpos,
                    "reversals_with_positive_total": int(len(Rf)),
                    "reversals_in_covered_strata": int(cov.size_rev.sum()),
                    "reversals_in_strata_with_fewer_than_min_controls": int(len(unc)),
                    "covered_share_of_retained": round(float(cov.size_rev.sum() / len(R)), 4),
                    "min_controls_per_stratum": MIN_CTRL,
                    "control_rows_in_covered_strata": int(cov.size_ctrl.sum()),
                    "reversal_regulators_in_covered_strata": int(Rf[in_cov].regulator_ensg.nunique()),
                    "observed_agreement_in_uncovered_strata": round(float(unc.agree.mean()), 4) if len(unc) else None,
                    "uncovered_strata": [{"abs_total_bin": f"[{T_BINS[int(tb)]}, {T_BINS[int(tb) + 1]})",
                                          "detection_tertile": int(db), "rev_n": int(len(g)),
                                          "rev_agree": round(float(g.agree.mean()), 4),
                                          "ctrl_n": int(c_all.get((tb, db), 0))}
                                         for (tb, db), g in unc.groupby(["tbin", "dbin"])]},
                "observed_reversal_agreement": round(float(obs), 4),
                "observed_ci_regulator_cluster_published": out["agreement_conditional_on_total"][name]["observed_ci_regulator_cluster"],
                "expected_from_controls": round(float(exp), 4),
                "excess": round(float(obs - exp), 4),
                **{k: v for k, v in c_info.items() if k != "expected_point"},
                "cluster_unit": ("pseudo-guide pair (one per regulator; two regulators share one pair)"
                                 if name == "technical_CAL" else "regulator")}

    # ---- 3. donor level ----
    U = bundle.unit_effects
    U = U[U.unit_status.eq(EST)]
    piv = U.pivot_table(index=["analysis_edge_id", "analysis_role", "regulator_ensg", "donor"], columns="condition",
                        values=["detection_component", "positive_intensity_component", "total_effect", "expected_sign"])
    piv = piv.dropna()
    orient = piv[("expected_sign", "Stim48hr")]
    dd = (piv[("detection_component", "Stim48hr")] - piv[("detection_component", "Rest")]) * orient
    di = (piv[("positive_intensity_component", "Stim48hr")] - piv[("positive_intensity_component", "Rest")]) * orient
    dt = (piv[("total_effect", "Stim48hr")] - piv[("total_effect", "Rest")]) * orient
    DU = pd.DataFrame({"det": dd, "int": di, "tot": dt}).reset_index()
    DU.columns = ["analysis_edge_id", "analysis_role", "regulator_ensg", "donor", "det", "int", "tot"]
    retained_ids = set(R.analysis_edge_id)
    DU = DU[(DU.analysis_role != "REVERSAL") | DU.analysis_edge_id.isin(retained_ids)]
    DU["agree_oriented"] = ((DU.det > 0) & (DU.int > 0)).astype(int)
    DU["int_dominant"] = (DU.int.abs() > DU.det.abs()).astype(int)
    donor = {}
    for role, g in DU.groupby("analysis_role"):
        donor[role] = {d: {"n": int(len(x)), "agree_oriented": round(float(x.agree_oriented.mean()), 4)}
                       for d, x in g.groupby("donor")}
    rev_u = DU[DU.analysis_role == "REVERSAL"]
    per_edge = rev_u.groupby("analysis_edge_id").agg(nd=("donor", "size"), agree=("agree_oriented", "mean"),
                                                    dom=("int_dominant", "mean"))
    edge_dom = (R.set_index("analysis_edge_id").oriented_delta__positive_intensity_component.abs()
                > R.set_index("analysis_edge_id").oriented_delta__detection_component.abs()).astype(int)
    pe3 = per_edge[per_edge.nd >= 3]
    donor["reversal_edges_with_3plus_donors"] = {
        "n_edges": int(len(pe3)),
        "agreement_in_every_donor": round(float((pe3.agree == 1).mean()), 4),
        "agreement_in_majority_of_donors": round(float((pe3.agree > 0.5).mean()), 4),
        "dominant_component_same_as_pooled_in_every_donor": round(float(
            (pe3.dom.round(6) == edge_dom.reindex(pe3.index).astype(float)).mean()), 4),
        "donor_rate_range_reversal": [min(v["agree_oriented"] for v in donor["REVERSAL"].values()),
                                      max(v["agree_oriented"] for v in donor["REVERSAL"].values())],
    }
    out["donor_level"] = donor

    # ---- 4. guide level ----
    guide = {}
    for role, g in S[S.summary_status.eq(EST)].groupby("analysis_role"):
        if role == "REVERSAL":
            g = g[g.analysis_status.eq(EST)]
        a_d, a_i = g.oriented_delta__guide_A_guide_detection_component, g.oriented_delta__guide_A_guide_positive_intensity_component
        b_d, b_i = g.oriented_delta__guide_B_guide_detection_component, g.oriented_delta__guide_B_guide_positive_intensity_component
        ok = a_d.notna() & a_i.notna() & b_d.notna() & b_i.notna()
        A = ((a_d > 0) & (a_i > 0))[ok]
        B = ((b_d > 0) & (b_i > 0))[ok]
        domA = (a_i.abs() > a_d.abs())[ok]
        domB = (b_i.abs() > b_d.abs())[ok]
        guide[role] = {"n": int(ok.sum()), "agree_guide_A": round(float(A.mean()), 4),
                       "agree_guide_B": round(float(B.mean()), 4),
                       "agree_both_guides": round(float((A & B).mean()), 4),
                       "guides_give_same_agreement_call": round(float((A == B).mean()), 4),
                       "guides_give_same_dominant_component": round(float((domA == domB).mean()), 4)}
    out["guide_level"] = guide

    if clustered:   # A12: the stored outputs must reproduce exactly; the new keys go to a new file
        stored = json.loads((OUT / "decomposition_calibration.json").read_text())
        assert json.loads(json.dumps(out, default=float)) == stored, "decomposition_calibration.json no longer reproduces"
        res = {"_what": "A12: clustered uncertainty for the agreement-at-matched-total comparison",
               "_reproduced_stored_json_exactly": True, "seed": SEED, "n_boot": N_BOOT,
               "agreement_conditional_on_total": clus}
        (OUT / "decomposition_calibration_clustered.json").write_text(json.dumps(res, indent=1, default=float))
        print(json.dumps(res, indent=1, default=float))
        return

    pd.DataFrame(strata_rows).to_csv(OUT / "decomposition_calibration_strata.tsv", sep="\t", index=False)
    (OUT / "decomposition_calibration.json").write_text(json.dumps(out, indent=1, default=float))
    print(json.dumps(out, indent=1, default=float))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--clustered", action="store_true",
                    help="A12: verify the stored JSON reproduces, add cluster-bootstrap intervals and denominators, "
                         "write decomposition_calibration_clustered.json (original outputs not rewritten)")
    main(clustered=ap.parse_args().clustered)
