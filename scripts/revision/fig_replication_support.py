#!/usr/bin/env python3
"""Supplementary figure: how far the catalogue's reversals reproduce (CSBJ R1, R2.2 / R3.1 / R3.2 / R3.4).

All values come from stored revision results; nothing is re-estimated here.
  a  donor-pair holdout, reversals against matched stable edges (holdout_attrition.json)
  b  guide 1 against guide 2 change between states, per edge (guide_level_holdout_census_edges.csv.gz)
  c  both-guide agreement by effect size, matched pairs only (guide_level_holdout_sdcaliper.json)
  d  census interaction z against mixed-model interaction z, per edge (interaction_contrast_edges,
     interaction_mixed_model_edges)
  e  Arce recurrence by our effect size, matched pairs (arce_matched_recurrence.json)
  f  guide and mixed-model status of the catalogue and the two high-magnitude subsets
     (high_magnitude_support_edges.csv.gz)
Every comparison uses one denominator: matched rates are never set against full-stratum rates.

Writes figures/FigS8.{png,pdf} and
data/revision/fig_replication_support.json (every plotted value).
Usage: python3 scripts/run_memory_guarded.py --job-kind render --estimated-peak-gib 1.5 \
           -- python3 scripts/revision/fig_replication_support.py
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

REVC, STAB = "#2a78d6", "#52514e"          # reversal, matched stable (B8 palette slots)
INK, MUTED, GRID, LIGHT = "#0b0b0b", "#52514e", "#d9d8d4", "#b9b8b4"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 7.5, "axes.edgecolor": MUTED,
                     "axes.linewidth": 0.6, "xtick.color": MUTED, "ytick.color": MUTED,
                     "axes.labelcolor": INK, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
                     "axes.spines.top": False, "axes.spines.right": False})


def j(name: str) -> dict:
    return json.loads((REV / name).read_text())


def dot(ax, x, y, lo, hi, col, hollow=False, horizontal=False):
    if horizontal:
        ax.plot([lo, hi], [y, y], color=col, lw=1.2, solid_capstyle="round", zorder=2)
        ax.scatter([x], [y], s=26, zorder=3, facecolors="white" if hollow else col, edgecolors=col, lw=1)
    else:
        ax.plot([x, x], [lo, hi], color=col, lw=1.2, solid_capstyle="round", zorder=2)
        ax.scatter([x], [y], s=26, zorder=3, facecolors="white" if hollow else col, edgecolors=col, lw=1)


def main() -> None:
    plotted: dict = {}
    fig = plt.figure(figsize=(8.27, 11.69))
    gs = fig.add_gridspec(3, 2, left=0.11, right=0.97, top=0.93, bottom=0.06, hspace=0.52, wspace=0.34)
    ax_a, ax_b = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1])
    ax_c, ax_d = fig.add_subplot(gs[1, 0]), fig.add_subplot(gs[1, 1])
    ax_e, ax_f = fig.add_subplot(gs[2, 0]), fig.add_subplot(gs[2, 1])
    fig.legend(handles=[plt.Line2D([], [], ls="", marker="o", ms=5, mfc=REVC, mec=REVC, label="Reversals"),
                        plt.Line2D([], [], ls="", marker="o", ms=5, mfc="white", mec=STAB,
                                   label="Stable edges matched on weaker-endpoint size and standard error"),
                        plt.Line2D([], [], color=LIGHT, ls="--", lw=1, label="Random signs")],
               loc="upper center", ncol=3, frameon=False, fontsize=7.5, bbox_to_anchor=(0.54, 0.985))

    # ---- a: donor-pair holdout, matched instances
    A = j("holdout_attrition.json")
    ra, ms = A["instance_level"]["reversals_with_a_match"], A["instance_level"]["matched_stable"]
    assert ra["discovery_instances"] == ms["discovery_instances"] == 7995
    rows = [("Significant at one endpoint or more", "significant_at_least_one_endpoint_heldout",
             "frac_significant_at_least_one_ci", None),
            ("Significant at both endpoints", "significant_both_endpoints_heldout_testable", "frac_testable_ci", None),
            ("Both signs recur, among those", "both_signs_match_among_testable",
             "both_signs_match_among_testable_ci", None),
            ("Both signs recur, no significance required", "both_signs_match_among_measured_unconditional",
             "both_signs_match_among_measured_ci", A["random_sign_expectation_both_match"])]
    plotted["a"] = []
    for i, (lab, key, ci, rnd) in enumerate(rows):
        y = len(rows) - 1 - i
        for arm, d, col, hol, dy in (("rev", ra, REVC, False, 0.14), ("stable", ms, STAB, True, -0.14)):
            v = d[key] / d["discovery_instances"] if isinstance(d[key], int) else d[key]
            lo, hi = d[ci]
            dot(ax_a, v * 100, y + dy, lo * 100, hi * 100, col, hol, horizontal=True)
            plotted["a"].append({"row": lab, "arm": arm, "rate": v, "ci": [lo, hi]})
        if rnd is not None:
            ax_a.plot([rnd * 100] * 2, [y - 0.3, y + 0.3], color=LIGHT, ls="--", lw=1, zorder=1)
        ax_a.text(1, y + 0.42, lab, fontsize=7, color=INK, va="center")
    ax_a.set_yticks([])
    ax_a.spines["left"].set_visible(False)
    ax_a.set_xlim(0, 105); ax_a.set_ylim(-0.5, len(rows) - 0.3)
    ax_a.set_xlabel("Held-out donor pair (%)")
    ax_a.grid(axis="x", color=GRID, lw=0.5); ax_a.set_axisbelow(True)
    ax_a.set_title("Donor-pair holdout, 7,995 matched instances", loc="left", fontsize=8.5, color=INK)

    # ---- b: guide 1 against guide 2, change between states
    G = pd.read_csv(REV / "guide_level_holdout_census_edges.csv.gz",
                    usecols=["kind", "both_avail", "guide_1_lfc_Rest", "guide_1_lfc_Stim48hr",
                             "guide_2_lfc_Rest", "guide_2_lfc_Stim48hr"])
    G = G[G["both_avail"].astype(bool)]
    d1 = G["guide_1_lfc_Stim48hr"] - G["guide_1_lfc_Rest"]
    d2 = G["guide_2_lfc_Stim48hr"] - G["guide_2_lfc_Rest"]
    rv = (G["kind"] == "rev").to_numpy()
    assert int(rv.sum()) == 3595, int(rv.sum())
    L = float(np.nanpercentile(np.abs(np.r_[d1, d2]), 99.5))
    ax_b.scatter(np.clip(d1[~rv], -L, L), np.clip(d2[~rv], -L, L), s=1.5, color=LIGHT, lw=0, alpha=0.35,
                 rasterized=True, zorder=1)
    ax_b.scatter(np.clip(d1[rv], -L, L), np.clip(d2[rv], -L, L), s=3, color=REVC, lw=0, alpha=0.55,
                 rasterized=True, zorder=2)
    ax_b.axhline(0, color=MUTED, lw=0.5); ax_b.axvline(0, color=MUTED, lw=0.5)
    ax_b.set_xlim(-L, L); ax_b.set_ylim(-L, L); ax_b.set_aspect("equal", adjustable="box")
    GJ = j("guide_level_holdout_sdcaliper.json")["part1_census_anchored"]["strata"][">0.0"]
    rho, agree = GJ["guide1_vs_guide2_delta_spearman_rev"]["rho"], GJ["guides_agree_on_delta_sign_rev"]
    ax_b.text(0.03, 0.97, f"3,595 reversals (blue)\nSpearman ρ = {rho:.2f}\nsame direction {agree * 100:.1f}%"
              f"\naxes clipped at ±{L:.1f}",
              transform=ax_b.transAxes, va="top", fontsize=7, color=INK,
              bbox=dict(fc="white", ec="none", pad=1, alpha=0.85))
    ax_b.set_xlabel("Guide 1: 48 h minus rest (log2FC)")
    ax_b.set_ylabel("Guide 2: 48 h minus rest (log2FC)")
    ax_b.set_title("Each guide fitted on its own cells", loc="left", fontsize=8.5, color=INK)
    plotted["b"] = {"n_rev": int(rv.sum()), "n_stable": int((~rv).sum()), "rho_rev": rho,
                    "same_direction_rev": agree, "clip": L}

    # ---- c: both-guide agreement by effect size, matched pairs
    S = j("guide_level_holdout_sdcaliper.json")["part1_census_anchored"]["strata"]
    strata = [(">0.0", "all"), (">0.25", "> 0.25"), (">0.5", "> 0.5"), (">1.0", "> 1.0")]
    plotted["c"] = []
    for x, (key, lab) in enumerate(strata):
        rb = S[key]["repro_both"]
        for arm, col, hol, dx in (("rev_matched", REVC, False, -0.12), ("stable_matched", STAB, True, 0.12)):
            dot(ax_c, x + dx, rb[arm]["rate"] * 100, rb[arm]["ci95"][0] * 100, rb[arm]["ci95"][1] * 100,
                col, hol)
        plotted["c"].append({"stratum": key, "pairs": S[key]["n_matched_pairs"],
                             "rev": rb["rev_matched"], "stable": rb["stable_matched"]})
    ax_c.axhline(6.25, color=LIGHT, ls="--", lw=1)
    ax_c.set_xticks(range(len(strata)))
    ax_c.set_xticklabels([f"{lab}\n{S[key]['n_matched_pairs']:,} pairs" for key, lab in strata], fontsize=6.5)
    ax_c.set_xlim(-0.5, len(strata) - 0.5); ax_c.set_ylim(55, 101)
    ax_c.set_xlabel("Weaker-endpoint |log2FC| at both endpoints")
    ax_c.set_ylabel("Both guides show both signs (%)")
    ax_c.text(0.98, 0.04, "random signs: 6.25%", transform=ax_c.transAxes, ha="right", fontsize=6.5,
              color=MUTED)
    ax_c.grid(axis="y", color=GRID, lw=0.5); ax_c.set_axisbelow(True)
    ax_c.set_title("Guide agreement by effect size", loc="left", fontsize=8.5, color=INK)

    # ---- d: census interaction z against mixed-model interaction z
    X = pd.read_csv(REV / "interaction_contrast_edges.csv.gz", usecols=["regulator", "target", "kind", "delta_z"])
    M = pd.read_csv(REV / "interaction_mixed_model_edges.csv.gz", usecols=["regulator", "target", "kind",
                                                                         "status", "z_inter"])
    D = M[M["status"] == "ok"].merge(X, on=["regulator", "target", "kind"], how="left", validate="one_to_one")
    assert D["delta_z"].notna().all() and len(D) == 8707, len(D)
    Z = float(np.nanpercentile(np.abs(np.r_[D["delta_z"], D["z_inter"]]), 99.5))
    for kind, col, s, a, zo in (("stable", LIGHT, 2, 0.5, 1), ("rev", REVC, 3, 0.5, 2)):
        d = D[D["kind"] == kind]
        ax_d.scatter(np.clip(d["delta_z"], -Z, Z), np.clip(d["z_inter"], -Z, Z), s=s, color=col, lw=0,
                     alpha=a, rasterized=True, zorder=zo)
    ax_d.axhline(0, color=MUTED, lw=0.5); ax_d.axvline(0, color=MUTED, lw=0.5)
    ax_d.set_xlim(-Z, Z); ax_d.set_ylim(-Z, Z); ax_d.set_aspect("equal", adjustable="box")
    V = j("interaction_mixed_model.verification.json")
    ax_d.text(0.03, 0.97, f"Spearman ρ = {V['vs_census_contrast']['spearman_z_all']:.2f}\n"
              f"{V['by_kind']['rev']['q05_right_sign']:,} of 4,379 reversals\nq < 0.05, reversal direction"
              f"\naxes clipped at ±{Z:.0f}",
              transform=ax_d.transAxes, va="top", fontsize=7, color=INK,
              bbox=dict(fc="white", ec="none", pad=1, alpha=0.85))
    ax_d.set_xlabel("Census contrast z (pooled effects)")
    ax_d.set_ylabel("Mixed-model interaction z")
    ax_d.set_title("Donor- and guide-aware mixed model", loc="left", fontsize=8.5, color=INK)
    plotted["d"] = {"n_edges": int(len(D)), "spearman_z": V["vs_census_contrast"]["spearman_z_all"], "clip": Z}

    # ---- e: Arce recurrence by our effect size, matched pairs
    R = j("arce_matched_recurrence.json")["datasets"]["perturbseq"]["recurrence_by_our_magnitude"]
    keys = [("minmag>0.0", "all"), ("minmag>0.25", "> 0.25"), ("minmag>0.5", "> 0.5")]
    plotted["e"] = []
    for x, (key, lab) in enumerate(keys):
        for lvl, mk, dx in (("matched", "o", -0.16), ("matched_L3", "s", 0.16)):
            d = R[key][lvl]
            ax_e.scatter([x + dx - 0.05], [d["rev_rate"] * 100], s=26, marker=mk, color=REVC, zorder=3)
            ax_e.scatter([x + dx + 0.05], [d["stable_rate"] * 100], s=26, marker=mk, facecolors="white",
                         edgecolors=STAB, lw=1, zorder=3)
            ax_e.plot([x + dx - 0.05, x + dx + 0.05], [d["rev_rate"] * 100, d["stable_rate"] * 100],
                      color=GRID, lw=1, zorder=2)
            plotted["e"].append({"stratum": key, "level": lvl, "pairs": d["n_rev"],
                                 "rev": d["rev_rate"], "stable": d["stable_rate"]})
    ax_e.axhline(50, color=LIGHT, ls="--", lw=1)
    ax_e.set_xticks(range(len(keys)))
    ax_e.set_xticklabels([f"{lab}\n{R[key]['matched']['n_rev']} pairs" for key, lab in keys], fontsize=6.5)
    ax_e.set_xlim(-0.5, len(keys) - 0.5); ax_e.set_ylim(-3, 80)
    ax_e.set_xlabel("Our weaker-endpoint |log2FC| at both endpoints")
    ax_e.set_ylabel("Recur in Arce et al. (%)")
    ax_e.legend(handles=[plt.Line2D([], [], ls="", marker="o", ms=5, mfc=INK, mec=INK,
                                    label="Level 1: opposite signs"),
                         plt.Line2D([], [], ls="", marker="s", ms=5, mfc=INK, mec=INK,
                                    label="Level 3: plus Arce interaction q < 0.05")],
                loc="upper left", frameon=False, fontsize=6.5, bbox_to_anchor=(0.0, 1.0))
    ax_e.grid(axis="y", color=GRID, lw=0.5); ax_e.set_axisbelow(True)
    ax_e.set_title("Recurrence in a separate dataset (11 regulators)", loc="left", fontsize=8.5, color=INK)

    # ---- f: guide and mixed-model status of catalogue and subsets
    T = pd.read_csv(REV / "high_magnitude_support_edges.csv.gz")
    assert len(T) == 4379
    gstat = np.where(~T["guide_evaluable"].astype(bool), "not evaluable",
                     np.where(T["guide_both_agree"].astype("boolean").fillna(False), "agree", "discordant"))
    mstat = np.where(~T["mm_fit_available"].astype(bool), "no fit",
                     np.where(T["mm_supported"].astype("boolean").fillna(False), "supported", "fitted, not supported"))
    subsets = [("All 4,379", T["weaker_abs_lfc"] > -1), ("532 (> 0.5)", T["weaker_abs_lfc"] > 0.5),
               ("100 (> 1.0)", T["weaker_abs_lfc"] > 1.0)]
    gcol = {"agree": REVC, "discordant": "#eb6834", "not evaluable": "#efeeeb"}
    mcol = {"supported": REVC, "fitted, not supported": "#eb6834", "no fit": "#efeeeb"}
    plotted["f"] = []
    yt, yl = [], []
    for i, (lab, msk) in enumerate(subsets):
        msk = msk.to_numpy()
        base = (len(subsets) - 1 - i) * 3
        for row, stat, cols, name in ((base + 1, gstat, gcol, "guides"), (base, mstat, mcol, "mixed model")):
            left = 0.0
            counts = {k: int((stat[msk] == k).sum()) for k in cols}
            for k, c in cols.items():
                w = counts[k] / msk.sum() * 100
                ax_f.barh(row, w, left=left, color=c, height=0.8, edgecolor="white", lw=0.6)
                if w >= 9:
                    ax_f.text(left + w / 2, row, f"{counts[k]:,}", ha="center", va="center", fontsize=6.5,
                              color="white" if c != "#efeeeb" else INK)
                left += w
            yt.append(row); yl.append(f"{lab}: {name}")
            plotted["f"].append({"subset": lab, "check": name, "counts": counts})
        both = int((msk & (gstat == "agree") & (mstat == "supported")).sum())
        ax_f.text(101, base + 0.5, f"both\n{both:,}", va="center", fontsize=6.5, color=INK)
        plotted["f"][-1]["both_checks"] = both
    assert [p["both_checks"] for p in plotted["f"] if "both_checks" in p] == [3166, 249, 36]
    ax_f.set_yticks(yt); ax_f.set_yticklabels(yl, fontsize=6.5)
    ax_f.set_xlim(0, 112); ax_f.set_xticks([0, 25, 50, 75, 100]); ax_f.set_xlabel("Share of reversals (%)")
    ax_f.spines["left"].set_visible(False); ax_f.tick_params(axis="y", length=0)
    ax_f.legend(handles=[plt.Rectangle((0, 0), 1, 1, color=REVC, label="agree / supported"),
                         plt.Rectangle((0, 0), 1, 1, color="#eb6834", label="discordant / not supported"),
                         plt.Rectangle((0, 0), 1, 1, color="#efeeeb", label="not evaluable / no fit")],
                loc="upper center", bbox_to_anchor=(0.45, -0.13), ncol=3, frameon=False, fontsize=6.5,
                handlelength=1, columnspacing=0.8)
    ax_f.set_title("Per-edge support (reported in S4 Table)", loc="left", fontsize=8.5, color=INK)

    for ax, lab in zip((ax_a, ax_b, ax_c, ax_d, ax_e, ax_f), "abcdef"):
        bb = ax.get_position()
        x0 = 0.015 if lab in "ace" else bb.x0 - 0.07
        fig.text(x0, bb.y1 + 0.012, lab, fontsize=11, fontweight="bold", color=INK)

    assert_no_overlaps(fig)
    # every text artist must sit inside the A4 canvas (the overlap check does not test this)
    fig.canvas.draw()
    rend, page = fig.canvas.get_renderer(), fig.bbox
    off = [t.get_text()[:40] for t in fig.findobj(plt.Text) if t.get_visible() and t.get_text().strip()
           and not (page.x0 <= t.get_window_extent(rend).x0 and t.get_window_extent(rend).x1 <= page.x1
                    and page.y0 <= t.get_window_extent(rend).y0 and t.get_window_extent(rend).y1 <= page.y1)]
    assert not off, f"text outside the page: {off}"
    OUT.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "pdf"):
        fig.savefig(OUT / f"FigS8.{ext}", dpi=300)
    (REV / "fig_replication_support.json").write_text(json.dumps(plotted, indent=1, default=float) + "\n")
    print("wrote", OUT / "FigS8.png")


if __name__ == "__main__":
    main()
