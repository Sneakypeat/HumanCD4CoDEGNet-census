#!/usr/bin/env python3
"""Review figure for B8 (R2 concern 4, R3 major 5): reversals under three normalisations.

Reads only stored outputs of alt_normalisation.py (HPC job 3111797) and
alt_normalisation_raw_decomposition.py, and asserts that every number it draws equals the value
those scripts wrote. Nothing is re-estimated here.

Panels a-d: measured on the 37-regulator subset. Panels e-f: the raw-count model checked on the 37,
then projected onto all 4,379 census reversals from the published effects.

Output: figures/FigS9.{png,pdf}  (A4 portrait)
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
REV = ROOT / "data/revision"
OUT = ROOT / "figures"
sys.path[:0] = [str(ROOT / "scripts"), str(ROOT / "scripts/analysis")]
from figure_overlap_check import assert_no_overlaps  # noqa: E402

# categorical slots 1-3 (validated all-pairs, light mode); the derived arm is neutral ink + hollow
ARM = {"CP10K": ("#2a78d6", "o", "CP10K (published method)"),
       "HK": ("#eb6834", "s", "Housekeeping size factors"),
       "RAW": ("#1baf7a", "^", "Raw counts, cell-number offset"),
       "RAWADJ": ("#52514e", "D", "Raw minus regulator's total-UMI shift")}
INK, MUTED, GRID = "#0b0b0b", "#52514e", "#d9d8d4"
STRATA = [("all", "All 37 regulators"), ("focal", "Seven named in text"),
          ("rna_shift", "15 largest RNA shift\n(14 estimable)"), ("random", "15 random")]
WHY_MARK = {"focal": ("o", "seven named"), "rna_shift": ("^", "15 largest shift"),
            "random": ("s", "15 random")}

plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 7.5, "axes.edgecolor": MUTED,
                     "axes.linewidth": 0.6, "xtick.color": MUTED, "ytick.color": MUTED,
                     "axes.labelcolor": INK, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
                     "axes.spines.top": False, "axes.spines.right": False})


def opp(a, b) -> np.ndarray:
    return (np.sign(a) != np.sign(b)).to_numpy()


def main() -> None:
    J = json.loads((REV / "alt_normalisation.json").read_text())
    D = json.loads((REV / "alt_normalisation_raw_decomposition.json").read_text())
    R = pd.read_csv(REV / "alt_normalisation_edges.csv.gz")
    P = pd.read_csv(REV / "alt_normalisation_raw_decomposition.per_regulator_37.csv")
    O = pd.read_csv(REV / "alt_normalisation_raw_decomposition.offset_vs_shift.csv")
    C = pd.read_csv(REV / "alt_normalisation_raw_decomposition.census_per_regulator.csv")

    # ---- every drawn number equals a stored one
    surv = {}
    for key, _ in STRATA:
        surv[key] = {a: J["survival"][a][key]["rev_opposite_signs"] for a in ("CP10K", "HK", "RAW")}
        surv[key]["RAWADJ"] = D["edges"][key]["raw_minus_shift_opposite"]
        surv[key]["n"] = D["edges"][key]["n_rev"]
        assert abs(D["edges"][key]["cp10k_opposite"] - surv[key]["CP10K"]) < 1e-12, key
    assert len(O) == D["offset_vs_shift"]["n"]
    r_os = float(np.corrcoef(O["shift"], O["offset"])[0, 1])
    assert abs(r_os - D["offset_vs_shift"]["r"]) < 1e-9
    # ZAP70 (largest-shift group) has no resting cells in donor D3, so none of its 6 reversals is
    # estimable in all four donors; the group's 152 reversals come from its other 14 regulators
    assert set(R.regulator) - set(P.regulator) == {"ZAP70"}
    assert len(P) == 36 and int(P.n_rev.sum()) == D["edges"]["all"]["n_rev"]
    assert abs(np.average(P.raw_kept, weights=P.n_rev) - D["edges"]["all"]["raw_opposite"]) < 1e-12
    assert abs(np.average(P.predicted_from_published, weights=P.n_rev)
               - D["published_model_validation"]["predicted_opposite"]) < 1e-12
    cen = D["census"]
    assert len(C) == cen["regulators_with_reversals"] and int(C.n.sum()) == cen["n_reversals_with_shift"]
    assert abs(np.average(C.predicted_raw_kept, weights=C.n)
               - cen["predicted_opposite_in_absolute_counts"]) < 1e-12
    qmean = {}
    for q, d in C.groupby("quartile"):
        qmean[q] = float(np.average(d.predicted_raw_kept, weights=d.n))
        assert abs(qmean[q] - cen["by_regulator_shift_quartile"][q]["predicted_opposite"]) < 1e-12
    hk_rho = J["agreement_with_CP10K"]["HK"]

    fig = plt.figure(figsize=(8.27, 11.69))
    gs = fig.add_gridspec(4, 6, left=0.17, right=0.97, top=0.935, bottom=0.05,
                          hspace=0.55, wspace=1.1, height_ratios=[1, 0.95, 1, 1])
    ax_a = fig.add_subplot(gs[0, 0:3]); ax_b = fig.add_subplot(gs[0, 3:6])
    ax_d = [fig.add_subplot(gs[1, 2 * i:2 * i + 2]) for i in range(3)]   # panel c (three views)
    ax_c = fig.add_subplot(gs[2, 0:3]); ax_e = fig.add_subplot(gs[2, 3:6])  # panels d, e
    ax_f = fig.add_subplot(gs[3, 0:6])

    # ---- a: survival by stratum and arm
    ys = np.arange(len(STRATA))[::-1]
    for (key, lab), y in zip(STRATA, ys):
        vals = [surv[key][a] * 100 for a in ARM]
        ax_a.plot([min(vals), max(vals)], [y, y], color=GRID, lw=2, zorder=1, solid_capstyle="round")
        for a, (col, mk, _) in ARM.items():
            hollow = a == "RAWADJ"
            ax_a.scatter(surv[key][a] * 100, y, marker=mk, s=34, zorder=3, linewidths=1.2,
                         facecolors="none" if hollow else col, edgecolors=col)
    ax_a.set_yticks(ys)
    ax_a.set_yticklabels([f"{lab}\nn = {surv[k]['n']:,} reversals" for k, lab in STRATA])
    ax_a.set_xlim(0, 104); ax_a.set_ylim(-0.6, len(STRATA) - 0.4)
    ax_a.set_xlabel("Reversals keeping opposite signs (%)")
    ax_a.grid(axis="x", color=GRID, lw=0.5); ax_a.set_axisbelow(True)
    y_rs = ys[[k for k, _ in STRATA].index("rna_shift")]
    ax_a.text(surv["rna_shift"]["RAW"] * 100 + 3, y_rs + 0.22,
              f"raw counts {surv['rna_shift']['RAW'] * 100:.1f}%", color=INK, fontsize=7)
    handles = [plt.Line2D([], [], ls="", marker=mk, ms=6, mec=col,
                          mfc="none" if a == "RAWADJ" else col, label=lab)
               for a, (col, mk, lab) in ARM.items()]
    fig.legend(handles=handles, loc="upper center", ncol=4, frameon=False, fontsize=7.5,
               bbox_to_anchor=(0.53, 0.985), handletextpad=0.3, columnspacing=1.4)
    ax_a.set_title("Reversal survival under each normalisation", loc="left", fontsize=8.5, color=INK)

    # ---- b: housekeeping vs CP10K, every edge, both states
    xs = np.concatenate([R.CP10K_Rest, R.CP10K_Stim48hr]); hs = np.concatenate([R.HK_Rest, R.HK_Stim48hr])
    ok = np.isfinite(xs) & np.isfinite(hs)
    ax_b.scatter(xs[ok], hs[ok], s=2, color=ARM["HK"][0], alpha=0.25, lw=0, rasterized=True)
    lim = np.nanpercentile(np.abs(np.r_[xs[ok], hs[ok]]), 99.9)
    ax_b.plot([-lim, lim], [-lim, lim], color=MUTED, lw=0.8, ls="--")
    ax_b.set_xlim(-lim, lim); ax_b.set_ylim(-lim, lim); ax_b.set_aspect("equal", adjustable="box")
    ax_b.set_xlabel("Effect, CP10K (log2)"); ax_b.set_ylabel("Effect, housekeeping (log2)")
    ax_b.text(0.96, 0.04, f"{ok.sum():,} edge-states\nSpearman {hk_rho['Rest_spearman']:.3f} rest\n"
              f"{hk_rho['Stim48hr_spearman']:.3f} at 48 h\n"
              f"{hk_rho['reversals_opposite_in_CP10K_that_stay_opposite'] * 100:.1f}% of reversals\nstay reversed",
              transform=ax_b.transAxes, ha="right", va="bottom", fontsize=7, color=INK)
    ax_b.set_title("Housekeeping agrees with CP10K", loc="left", fontsize=8.5, color=INK)

    # ---- d: raw minus CP10K offset equals the regulator's total-UMI shift
    for why, (mk, lab) in WHY_MARK.items():
        d = O[O.why == why]
        ax_c.scatter(d["shift"], d["offset"], marker=mk, s=22, facecolors="none",
                     edgecolors=INK, linewidths=0.8, label=lab)
    lo, hi = O[["shift", "offset"]].min().min() - 0.08, O[["shift", "offset"]].max().max() + 0.08
    ax_c.plot([lo, hi], [lo, hi], color=MUTED, lw=0.8, ls="--")
    ax_c.set_xlim(lo, hi); ax_c.set_ylim(lo, hi); ax_c.set_aspect("equal", adjustable="box")
    ax_c.set_xlabel("Knockdown's total-UMI shift, measured from\ntotal counts (log2, one point = regulator x state)")
    ax_c.set_ylabel("Median (raw - CP10K) effect (log2)")
    o = D["offset_vs_shift"]
    ax_c.text(0.04, 0.95, f"slope {o['slope']:.2f}, r = {o['r']:.3f}\nn = {o['n']}",
              transform=ax_c.transAxes, va="top", fontsize=7, color=INK)
    ax_c.legend(loc="lower right", frameon=False, fontsize=6.5, handletextpad=0.2, borderaxespad=0.2)
    ax_c.set_title("Raw counts = CP10K + one total-RNA term", loc="left", fontsize=8.5, color=INK)

    # ---- c: the 152 reversals of the 15 largest-shift regulators, Rest vs 48 h
    rs = R[(R.kind == "rev") & (R.why == "rna_shift")].copy()
    sh = (pd.read_csv(REV / "alt_norm_pass1.shift.csv").groupby(["gene", "state"])
          .log2_umi_shift.mean().unstack("state"))
    rs["s_R"] = sh.reindex(rs.regulator)["Rest"].to_numpy()
    rs["s_S"] = sh.reindex(rs.regulator)["Stim48hr"].to_numpy()
    panels = [("CP10K", rs.CP10K_Rest, rs.CP10K_Stim48hr, "CP10K"),
              ("RAW", rs.RAW_Rest, rs.RAW_Stim48hr, "Raw counts"),
              ("RAWADJ", rs.RAW_Rest - rs.s_R, rs.RAW_Stim48hr - rs.s_S, "Raw minus shift")]
    keep = np.ones(len(rs), bool)
    for _, x, y, _ in panels:
        keep &= np.isfinite(x.to_numpy()) & np.isfinite(y.to_numpy())
    assert keep.sum() == surv["rna_shift"]["n"], keep.sum()
    L = 2.6
    for ax, (arm, x, y, lab) in zip(ax_d, panels):
        x, y = x[keep], y[keep]
        frac = opp(x, y).mean()
        ref = surv["rna_shift"][arm]
        assert abs(frac - ref) < 1e-12, (arm, frac, ref)
        ax.fill_between([-L, 0], 0, L, color="#efeeeb", lw=0, zorder=0)
        ax.fill_between([0, L], -L, 0, color="#efeeeb", lw=0, zorder=0)
        ax.axhline(0, color=MUTED, lw=0.6); ax.axvline(0, color=MUTED, lw=0.6)
        col, mk, _ = ARM[arm]
        ax.scatter(x.clip(-L, L), y.clip(-L, L), s=9, marker="o", lw=0.6,
                   facecolors="none" if arm == "RAWADJ" else col, edgecolors=col, alpha=0.8)
        ax.set_xlim(-L, L); ax.set_ylim(-L, L); ax.set_aspect("equal", adjustable="box")
        ax.set_xlabel("Effect at rest (log2)")
        ax.set_title(f"{lab}: {frac * 100:.1f}% opposite", loc="left", fontsize=8, color=INK)
    ax_d[0].set_ylabel("Effect at 48 h (log2)")
    ax_d[0].text(-L + 0.15, L - 0.2, "shaded =\nopposite signs", va="top", fontsize=6.5, color=MUTED)

    # ---- e: validation of the published-effect model on the 37
    for why, (mk, lab) in WHY_MARK.items():
        d = P[P.why == why]
        ax_e.scatter(d.predicted_from_published * 100, d.raw_kept * 100, marker=mk,
                     s=8 + d.n_rev * 0.6, facecolors="none", edgecolors=INK, linewidths=0.8, label=lab)
    ax_e.plot([0, 100], [0, 100], color=MUTED, lw=0.8, ls="--")
    ax_e.set_xlim(-3, 103); ax_e.set_ylim(-3, 103); ax_e.set_aspect("equal", adjustable="box")
    ax_e.set_xlabel("Predicted from published effects + shift (%)")
    ax_e.set_ylabel("Observed in raw counts (%)")
    v = D["published_model_validation"]
    ax_e.text(0.04, 0.96, f"predicted {v['predicted_opposite'] * 100:.1f}%\nobserved "
              f"{v['observed_raw_opposite'] * 100:.1f}%\nper-edge agreement\n{v['per_edge_agreement'] * 100:.1f}%"
              "\nsize = reversals", transform=ax_e.transAxes, va="top", fontsize=7, color=INK)
    ax_e.legend(handles=[plt.Line2D([], [], ls="", marker=mk, ms=5, mfc="none", mec=INK, label=lab)
                         for mk, lab in WHY_MARK.values()],
                loc="lower right", frameon=False, fontsize=6.5, handletextpad=0.2, borderaxespad=0.2)
    ax_e.set_title("Projection model checked on the subset", loc="left", fontsize=8.5, color=INK)

    # ---- f: census-wide projection, one point per regulator
    ax_f.scatter(C.abs_shift, C.predicted_raw_kept * 100, s=6 + C.n * 0.5, facecolors="none",
                 edgecolors=ARM["RAW"][0], linewidths=0.7, alpha=0.9)
    for q, d in C.groupby("quartile"):
        x0, x1 = d.abs_shift.min(), d.abs_shift.max()
        ax_f.plot([x0, x1], [qmean[q] * 100] * 2, color=INK, lw=2, solid_capstyle="round")
        ax_f.text(x1, qmean[q] * 100 + 3, f"{q} {qmean[q] * 100:.1f}%", ha="right", va="bottom",
                  fontsize=7, color=INK, bbox=dict(fc="white", ec="none", pad=0.8, alpha=0.9))
    ax_f.set_xlabel("Regulator's total-UMI shift, |log2|, mean of rest and 48 h")
    ax_f.set_ylabel("Reversals projected to keep\nopposite signs in raw counts (%)")
    ax_f.set_ylim(-5, 122); ax_f.grid(axis="y", color=GRID, lw=0.5); ax_f.set_axisbelow(True)
    ax_f.text(0.99, 0.985, f"{cen['n_predicted_opposite']:,} of {cen['n_reversals_total']:,} reversals "
              f"({cen['predicted_opposite_in_absolute_counts'] * 100:.1f}%) across {cen['regulators_with_reversals']} "
              "regulators\nPoint = regulator, size = its reversals; bar = quartile mean weighted by reversals",
              transform=ax_f.transAxes, ha="right", va="top", fontsize=7, color=INK)
    ax_f.set_yticks([0, 20, 40, 60, 80, 100])
    ax_f.set_title("Projected to all 4,379 census reversals (published effects + each regulator's shift)",
                   loc="left", fontsize=8.5, color=INK)

    for ax, lab in [(ax_a, "a"), (ax_b, "b"), (ax_d[0], "c"), (ax_c, "d"), (ax_e, "e"), (ax_f, "f")]:
        bb = ax.get_position()
        fig.text(bb.x0 - (0.15 if lab == "a" else 0.065), bb.y1 + 0.012, lab, fontsize=11, fontweight="bold", color=INK)

    assert_no_overlaps(fig)
    OUT.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "pdf"):
        fig.savefig(OUT / f"FigS9.{ext}", dpi=300)
    print("wrote", OUT / "FigS9.png")


if __name__ == "__main__":
    main()
