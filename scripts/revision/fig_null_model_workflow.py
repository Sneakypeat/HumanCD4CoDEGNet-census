#!/usr/bin/env python3
"""Supplementary Figure S10: the null and reference models of the study and the question each tests.

Reviewer 3 (minor 7) asked for a workflow diagram identifying the different null models and the
hypotheses each tests. Every row is taken from the R1 manuscript text (Results, Methods or figure
legends of submission/R1/MANUSCRIPT_R1.md and FIGURE_LEGENDS_R1.md); nothing is computed here, so
the figure carries no numbers beyond those the manuscript states.

Output: figures/FigS10.{pdf,png} (A4 portrait, 300 dpi PNG).
Guards: text-text and text-line collisions (figure_overlap_check), every text inside its own table
cell, every text on the page, minimum font size 6.5 pt.
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.font_manager import FontProperties  # noqa: E402
from matplotlib.patches import FancyBboxPatch, Rectangle  # noqa: E402
from matplotlib.textpath import TextToPath  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "figures"
sys.path[:0] = [str(ROOT / "scripts"), str(ROOT / "scripts/analysis")]
from figure_overlap_check import assert_no_overlaps  # noqa: E402

plt.rcParams.update({"font.family": "Arial", "pdf.fonttype": 42, "ps.fonttype": 42})
INK, MUTED, RULE, SPINE = "#0b0b0b", "#52514e", "#d9d8d4", "#9e9d99"
ACCENT, ACCENT_BG, GREY_TXT = "#2a78d6", "#e9f1fb", "#7a7975"
FS, FS_HEAD, FS_GROUP, LINE = 6.5, 6.8, 7.2, 1.22     # font sizes (pt) and line spacing
W, H = 8.27 * 72, 11.69 * 72                         # A4 portrait, points
LEFT, RIGHT, TOP, BOTTOM = 0.42 * 72, 0.42 * 72, 0.40 * 72, 0.40 * 72
SPINE_X = LEFT + 5
TABLE_X0 = LEFT + 16
COLS = [("Null or reference model", 150), ("Holds fixed", 152), ("Tests whether", 158), ("Reported in", 0)]
PAD_X, PAD_Y = 3.0, 2.6

# (model, holds fixed, tests whether, reported in, uncalibrated?)
GROUPS = [
    ("1   Census: could part of the count be noise?", [
        ("Endpoint-difference contrast",
         "Each edge's two coefficients and standard errors; approximate, as the same donors contribute to both states",
         "The two endpoint coefficients differ (BH FDR < 0.05)", "Results; S5 Table", False),
        ("Storey's method, each state", "Each state's tests separately",
         "Proportion of true null tests and expected false-discovery rate; this gives no count of false reversals",
         "Results", False),
        ("Non-targeting pseudo-perturbation null", "Cells carrying non-targeting guides",
         "Could not be calibrated to the published estimator, so it is not used for a count",
         "Supplementary Note 1", True),
        ("Regulator resampling (20,000 resamples)", "Each regulator with all its edges",
         "95% interval of the 5.2% reversal rate (4.4–6.2%)", "Results", False),
    ]),
    ("2   Replication across donors, guides and datasets", [
        ("Within-regulator target-label permutation (B = 2,000)", "Each regulator's sign composition",
         "Both endpoint signs recur in the held-out donor pair beyond chance (null 2.3%)", "Fig. 1g", False),
        ("Matched stable edges", "Same regulator and fold; size and standard error of the weaker endpoint",
         "Reversals recur as often as comparable stable edges across donor pairs and guides (random signs: 25% and 6.25%)",
         "S6 Table; Fig. 1h; Fig. S8", False),
        ("Negative-binomial mixed model", "Random guide and donor effects on the knockdown effect and on its change between states",
         "The change between states is supported in the raw counts", "S4 Table; Fig. S8", False),
        ("Regulator-stratified Mantel–Haenszel odds ratio; matched stable edges",
         "Shared regulators; 10,000 bootstrap resamples",
         "Reversal edges reverse again in Arce et al. more often than stable edges of the same regulators",
         "Fig. 3g; Fig. S2a", False),
    ]),
    ("3   Regulator-side organisation", [
        ("Fisher exact test within out-degree decile",
         "The decile's reversal total; calibration censuses keep every regulator's out-degree and each bin's reversal total",
         "A regulator carries more or fewer reversals than its out-degree predicts", "Fig. 2a,b", False),
        ("Target-aware null (20,000 simulations)",
         "Each target's own reversal rate, estimated without the regulator under test; the regulator's out-degree decile",
         "Enrichment exceeds the targets' own tendency to reverse", "S7 Table", False),
        ("Target-margin null (200 draws)", "Every regulator's out-degree and every target's reversal total",
         "Reversal burden departs from a constant per-edge reversal probability", "Fig. S1b", False),
        ("Regulator-opportunity-preserving permutations (20,000)", "Each regulator's opportunity",
         "KEGG pathways are over-represented among reversal targets after family-wide correction", "Fig. 2d", False),
        ("Within-regulator permutation of 8 h values; noise null", "Each regulator's reversing edges",
         "8 h z-statistics are coherent with the resting state", "Fig. S1d,e", False),
        ("Mechanism-test nulls (M22 to M24)",
         "Reversal labels shuffled within regulators; target trajectory shapes shuffled between genes",
         "Direct binding, activation timing or promoter class separate reversing from stable edges", "Fig. S6", False),
    ]),
    ("4   Target-side organisation", [
        ("Within-regulator permutation of reversal labels and resting signs",
         "Each regulator's reversal count and eligible target pool",
         "Reversals reach fewer targets than expected; resting signs agree within targets",
         "Fig. 3a; Figs. S2b, S5c", False),
        ("Target-conditioned null (B = 5,000)", "Each target's reversal count and resting sign composition",
         "More targets are single-orientation than chance gives", "Fig. 3b", False),
        ("Fixed-margin curveball null",
         "Each regulator's reversal count and each target's reversal burden; edges eligible in both states",
         "Regulator pairs share reversal targets beyond their burdens", "Fig. 3e,f", False),
        ("Exact null within regulator-by-Rest-sign strata (banks of 10,000)",
         "Reversal counts and eligible target pools",
         "Gene sets shift toward high network-adjusted reversal burden", "Fig. 3d; Fig. S4; S2 Table", False),
        ("Donor AUC against 0.5", "Each donor's 0–48 h target responses",
         "Targets carrying lost effects rise more on activation than targets carrying gained effects",
         "Fig. 2g,h", False),
        ("Target-conditioned hypergeometric null (B = 100,000); reassignment within regulator and resting sign (B = 10,000)",
         "Each target's reversal count; groups of edges sharing a regulator and a resting sign",
         "A target's reversal score tracks its external activation response", "Fig. 2i", False),
        ("Target-label permutations (20,000)", "Target network connectivity and measured activation response",
         "Reversals concentrate on the effector landmark set", "Fig. 4f", False),
    ]),
    ("5   Technical explanations: activation, normalisation, composition, single-cell components", [
        ("Stable edges within each activation level", "Activation levels set on each donor's own controls",
         "Reversals keep their signs when activation state is held fixed", "Results", False),
        ("Out-degree-matched Mantel–Haenszel; regulator RNA-output shift", "Regulator out-degree",
         "Normalisation to captured RNA manufactures reversals", "Fig. S5", False),
        ("Matched stable edges; permutation null (protein pilot)", "Eight overlapping regulators",
         "Reversal edges carry excess activation-state composition", "Fig. S3e", False),
        ("Non-targeting technical envelopes (95th percentile)",
         "All targets together, or the 200 pseudo-perturbations closest in target detection and expression",
         "A detection or intensity component exceeds technical variation", "Fig. 4b,d", False),
        ("Non-targeting controls at matched total change", "Total change",
         "Detection and intensity share the sign of the total beyond what the construction gives",
         "Fig. 4c; Results", False),
    ]),
]
CENSUS = ("Census: 617 regulators, 83,489 edges significant at rest and 48 h; 4,379 reversals (5.2%).  "
          "Randomisation nulls preserve only the margins named; regulators are the resampling unit wherever both are available.")

_T2P = TextToPath()


def width(s: str, size: float, bold: bool = False) -> float:
    prop = FontProperties(family="Arial", size=size, weight="bold" if bold else "normal")
    return _T2P.get_text_width_height_descent(s, prop, ismath=False)[0]


NB = "\u00a0"


def keep_together(s: str) -> str:
    """Non-breaking spaces inside units that must not wrap: "Fig. 1h", "B = 2,000", "< 0.05", "S5 Table", "8 h"."""
    s = re.sub(r"\b(Figs?\.) ", rf"\1{NB}", s)
    s = re.sub(r"\bB = ", f"B{NB}={NB}", s)
    s = re.sub(r"< (\d)", rf"<{NB}\1", s)
    s = re.sub(r"\b(S\d) Table", rf"\1{NB}Table", s)
    s = re.sub(r"\b(\d+) h\b", rf"\1{NB}h", s)
    return s


def wrap(s: str, maxw: float, size: float, bold: bool = False) -> list[str]:
    lines, cur = [], ""
    for word in keep_together(s).split(" "):
        trial = f"{cur} {word}".strip()
        if width(trial, size, bold) <= maxw:
            cur = trial
        else:
            assert cur, f"word wider than its column: {word!r}"
            lines.append(cur)
            cur = word
    return lines + [cur]


def main() -> None:
    assert "—" not in repr(GROUPS) + CENSUS, "em dash in figure text"
    col_w = [w for _, w in COLS]
    col_w[-1] = (W - RIGHT) - TABLE_X0 - sum(col_w[:-1])
    col_x = [TABLE_X0 + sum(col_w[:i]) for i in range(len(col_w))]
    lh = FS * LINE

    fig = plt.figure(figsize=(W / 72, H / 72))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, W)
    ax.set_ylim(0, H)
    ax.axis("off")
    cells: list[tuple[object, tuple[float, float, float, float]]] = []   # (text artist, cell rect x0, x1, y0, y1)

    # census box
    y = H - TOP
    census_lines = wrap(CENSUS, (W - RIGHT) - LEFT - 2 * PAD_X - 4, FS_HEAD, bold=False)
    box_h = len(census_lines) * FS_HEAD * LINE + 2 * PAD_Y + 2
    ax.add_patch(FancyBboxPatch((LEFT, y - box_h), (W - RIGHT) - LEFT, box_h, boxstyle="round,pad=0,rounding_size=3",
                                fc="#f4f4f2", ec=SPINE, lw=0.6))
    t = ax.text(LEFT + PAD_X + 2, y - PAD_Y - 1, "\n".join(census_lines), fontsize=FS_HEAD, color=INK, va="top",
                ha="left", linespacing=LINE)
    cells.append((t, (LEFT, W - RIGHT, y - box_h, y)))
    spine_top = y - box_h
    y -= box_h + 6

    # column header
    hh = FS_HEAD * LINE + 2 * PAD_Y
    for (name, _), x, w in zip(COLS, col_x, col_w):
        t = ax.text(x + PAD_X, y - PAD_Y, name, fontsize=FS_HEAD, fontweight="bold", color=MUTED, va="top", ha="left")
        cells.append((t, (x, x + w, y - hh, y)))
    y -= hh
    ax.plot([TABLE_X0, W - RIGHT], [y, y], color=MUTED, lw=0.7)

    ticks = []
    for title, rows in GROUPS:
        gh = FS_GROUP * LINE + 2 * PAD_Y + 1
        y -= 3
        ax.add_patch(Rectangle((TABLE_X0, y - gh), (W - RIGHT) - TABLE_X0, gh, fc=ACCENT_BG, ec="none"))
        t = ax.text(TABLE_X0 + PAD_X, y - gh / 2, title, fontsize=FS_GROUP, fontweight="bold", color=ACCENT,
                    va="center", ha="left")
        cells.append((t, (TABLE_X0, W - RIGHT, y - gh, y)))
        ticks.append(y - gh / 2)
        y -= gh
        for i, row in enumerate(rows):
            *texts, grey = row
            # path-based widths run a little narrower than rendered text, so wrap 8% short of the cell
            wrapped = [wrap(s, 0.92 * (w - 2 * PAD_X), FS, bold=(k == 0)) for k, (s, w) in enumerate(zip(texts, col_w))]
            rh = max(len(w) for w in wrapped) * lh + 2 * PAD_Y
            for k, (lines, x, w) in enumerate(zip(wrapped, col_x, col_w)):
                t = ax.text(x + PAD_X, y - PAD_Y, "\n".join(lines), fontsize=FS, va="top", ha="left",
                            linespacing=LINE, fontweight="bold" if k == 0 else "normal",
                            color=GREY_TXT if grey else INK, fontstyle="italic" if grey else "normal")
                cells.append((t, (x, x + w, y - rh, y)))
            y -= rh
            if i < len(rows) - 1:
                ax.plot([TABLE_X0, W - RIGHT], [y, y], color=RULE, lw=0.5)
        ax.plot([TABLE_X0, W - RIGHT], [y, y], color=MUTED, lw=0.6)
    assert y >= BOTTOM, f"table runs {BOTTOM - y:.0f} pt below the bottom margin"

    # workflow spine: census box down to every question group
    ax.plot([SPINE_X, SPINE_X], [spine_top, ticks[-1]], color=SPINE, lw=1.0, solid_capstyle="butt")
    for ty in ticks:
        ax.plot([SPINE_X, TABLE_X0 - 1.5], [ty, ty], color=SPINE, lw=1.0)
        ax.plot([TABLE_X0 - 1.5], [ty], marker=">", ms=3.2, color=SPINE, mec="none")

    # guards
    assert_no_overlaps(fig)
    rend, page = fig.canvas.get_renderer(), fig.bbox
    px = fig.dpi / 72
    bad, small = [], []
    for t, (x0, x1, y0, y1) in cells:
        b = t.get_window_extent(rend)
        if not (b.x0 >= x0 * px - 0.5 and b.x1 <= x1 * px + 0.5 and b.y0 >= y0 * px - 0.5 and b.y1 <= y1 * px + 0.5):
            bad.append(t.get_text()[:50])
        if t.get_fontsize() < 6.5:
            small.append(t.get_text()[:30])
    assert not bad, f"text outside its cell: {bad}"
    assert not small, f"font below 6.5 pt: {small}"
    off = [t.get_text()[:40] for t in fig.findobj(plt.Text) if t.get_visible() and t.get_text().strip()
           and not (page.x0 <= t.get_window_extent(rend).x0 and t.get_window_extent(rend).x1 <= page.x1
                    and page.y0 <= t.get_window_extent(rend).y0 and t.get_window_extent(rend).y1 <= page.y1)]
    assert not off, f"text outside the page: {off}"

    OUT.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "pdf"):
        fig.savefig(OUT / f"FigS10.{ext}", dpi=300)
    n = sum(len(r) for _, r in GROUPS)
    print(f"wrote {OUT / 'FigS10.png'}: {n} models in {len(GROUPS)} groups; "
          f"bottom margin {(y - BOTTOM) / 72:.2f} in; overlap, cell and page checks passed")


if __name__ == "__main__":
    main()
