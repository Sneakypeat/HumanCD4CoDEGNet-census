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
"""
from __future__ import annotations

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


def main() -> None:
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
        bexp = []
        for _ in range(N_BOOT):
            num = 0.0
            for s, row in cov.iterrows():
                a = Cg[s]
                num += row.size_rev * rng.choice(a, len(a)).mean()
            bexp.append(num / cov.size_rev.sum())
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

    pd.DataFrame(strata_rows).to_csv(OUT / "decomposition_calibration_strata.tsv", sep="\t", index=False)
    (OUT / "decomposition_calibration.json").write_text(json.dumps(out, indent=1, default=float))
    print(json.dumps(out, indent=1, default=float))


if __name__ == "__main__":
    main()
