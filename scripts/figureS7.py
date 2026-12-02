#!/usr/bin/env python3
"""Supplementary Figure S7: how far regulator maps move between donors and between states.

a  Median correlation between regulator maps (knockdown z-scores over measured genes) for each
   combination of state (Rest, 8 h, 48 h) and donor pair (A, B: the two halves of each disjoint
   donor split, averaged over the three splits), over regulators with reliable maps in all states.
b  State rewiring gap for the five regulators labelled in c: within-state donor-pair correlation (dark circle),
   same-donor intermediate (triangle) and Rest-versus-48 h (light circle) correlations; faint points are the
   individual donor-pair correlations. Reference lines: 287-regulator medians from a.
c  Per regulator, Rest versus 48 h: donor concordance (state-shared map across donor pairs) against
   state concordance (donor-shared map across states); below the diagonal the state moves the map
   more than donors do.
d  Replication of hits in the independent donor pair, by |z| in the discovery pair, for
   state-specific and shared hits; dashed: the hit is also absent from the other state.
Numbers are asserted against data/donor_stability/*.json.

Outputs figures/FigS7.{pdf,png,jpg}
"""
from __future__ import annotations

import itertools
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "scripts"), str(ROOT / "scripts/analysis")]
import figstyle as S  # noqa: E402
from figure_overlap_check import assert_no_overlaps  # noqa: E402

D = ROOT / "data/donor_stability"
T = pd.read_csv(D / "hpc_614490/donor_vs_context_regulators.tsv", sep="\t")
SY = pd.read_csv(D / "donor_vs_state_symmetric_regulators.tsv", sep="\t")
J = json.loads((D / "donor_vs_state_symmetric.json").read_text())
H = pd.read_csv(D / "hpc_614490/donor_vs_context_hit_replication.tsv", sep="\t")
STATES = ("Rest", "Stim8hr", "Stim48hr")
LAB = {"Rest": "Rest", "Stim8hr": "8 h", "Stim48hr": "48 h"}
PAIRKEY = {frozenset(("Rest", "Stim8hr")): "Rest_Stim8hr", frozenset(("Rest", "Stim48hr")): "Rest_Stim48hr",
           frozenset(("Stim8hr", "Stim48hr")): "Stim8hr_Stim48hr"}

pr = J["Rest_vs_Stim48hr"]["paired"]
assert pr["n"] == 256 and abs(pr["share_state_moves_more"] - 0.8086) < 1e-3 and pr["wilcoxon_p"] < 1e-26
assert abs(pr["median_rho_state"] - 0.6617) < 1e-3 and abs(pr["median_rho_donor"] - 0.8056) < 1e-3


def matrix(row: pd.Series) -> np.ndarray:
    """6 x 6 map-correlation matrix, order Rest A, Rest B, 8 h A, 8 h B, 48 h A, 48 h B."""
    M = np.eye(6)
    for i in range(6):
        for j in range(6):
            if i == j:
                continue
            si, sj, same_pair = STATES[i // 2], STATES[j // 2], (i % 2) == (j % 2)
            if si == sj:
                M[i, j] = row[f"pearson_R_donor_{si}"]
            else:
                k = PAIRKEY[frozenset((si, sj))]
                M[i, j] = row[f"pearson_R_same_{k}"] if same_pair else row[f"pearson_R_cross_{k}"]
    return M


cols = [f"pearson_R_donor_{s}" for s in STATES] + [f"pearson_R_{t}_{k}" for t in ("same", "cross") for k in PAIRKEY.values()]
rel = T[(T[[f"pearson_R_donor_{s}" for s in STATES]] >= 0.2).all(1) & T[cols].notna().all(1)]
agg = np.median(np.stack([matrix(r) for _, r in rel.iterrows()]), axis=0)
TICKS = [f"{LAB[s]} {d}" for s in STATES for d in ("A", "B")]

P = S.PAL
S.setup(scale=0.8)
fig = plt.figure(figsize=(7.2, 7.0), facecolor="white")
gs = fig.add_gridspec(2, 2, hspace=0.42, wspace=0.42, left=0.09, right=0.97, top=0.94, bottom=0.07)
VMAX, CMAP = 0.8, "Purples"

ax = fig.add_subplot(gs[0, 0])
im = ax.imshow(np.where(np.eye(6, dtype=bool), np.nan, agg), cmap=CMAP, vmin=0, vmax=VMAX)
for i in range(6):
    for j in range(6):
        if i != j:
            ax.text(j, i, f"{agg[i, j]:.2f}", ha="center", va="center", fontsize=5.6,
                    color="white" if agg[i, j] > 0.45 * VMAX else P["INK"])
ax.set_xticks(range(6)); ax.set_xticklabels(TICKS, rotation=45, ha="right")
ax.set_yticks(range(6)); ax.set_yticklabels(TICKS)
for k in (1.5, 3.5):
    ax.plot([k, k], [-0.5, 5.5], color="white", lw=1.6); ax.plot([-0.5, 5.5], [k, k], color="white", lw=1.6)
ax.set_title(f"Map correlation, median of {len(rel)} regulators", fontsize=7.6)
cb = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.03); cb.set_label("Pearson r", fontsize=6.4)
S.panel_tag(ax, "a", dx=-0.32, dy=1.1)

# b: state rewiring gap (dumbbell) for the five regulators labelled in c. Means are the HPC split averages used
# in a and c. Intermediate and endpoint are same-donor comparisons, so each gap changes one factor only, as in c.
# Faint points are the individual donor-pair correlations behind the within-state and endpoint means.
EXJ = json.loads((D / "example_maps_check.json").read_text())
FOCAL = ["CCNC", "TADA2B", "ARNT", "AHR", "MED12"]
# the left fifth of the cell holds the two-line regulator labels, clear of the colour bar of a
ax = fig.add_subplot(gs[0, 1].subgridspec(1, 2, width_ratios=[0.2, 0.8], wspace=0)[0, 1])
assert agg[0, 4] == agg[1, 5]
med_w, med_e = float(np.mean([agg[0, 1], agg[2, 3], agg[4, 5]])), float(agg[0, 4])
ax.plot([med_w, med_w], [-0.5, len(FOCAL) - 0.5], color="#9e9e9e", ls="--", lw=0.8, zorder=1)
ax.plot([med_e, med_e], [-0.5, len(FOCAL) - 0.5], color="#bdbdbd", ls=":", lw=0.9, zorder=1)
for i, name in enumerate(FOCAL):
    row, per = T[T["regulator"] == name].iloc[0], EXJ["regulators"][name]
    w_mu = float(np.mean([row[f"pearson_R_donor_{st}"] for st in STATES]))
    m_mu = float(np.mean([row["pearson_R_same_Rest_Stim8hr"], row["pearson_R_same_Stim8hr_Stim48hr"]]))
    e_mu = float(row["pearson_R_same_Rest_Stim48hr"])
    within = np.array([v for st in STATES for v in per["donor"][st]])                    # 3 states x 3 splits
    endpt = np.array([v for ab in per["same_members"]["Rest_Stim48hr"] for v in ab])    # 3 splits x pairs A, B
    assert abs(within.mean() - w_mu) < 1e-5 and abs(endpt.mean() - e_mu) < 1e-5, name
    assert e_mu < m_mu < w_mu and min(within.min(), endpt.min()) > 0 and max(within.max(), endpt.max()) < 0.95, name
    ax.plot([e_mu, m_mu], [i, i], color="#9e9ac8", lw=2.2, zorder=2, solid_capstyle="butt")
    ax.plot([m_mu, w_mu], [i, i], color="#54278f", lw=2.2, zorder=2, solid_capstyle="butt")
    ax.scatter(within, np.full(len(within), i - 0.2), color="#3f007d", alpha=0.35, s=9, linewidth=0, zorder=3)
    ax.scatter(endpt, np.full(len(endpt), i + 0.2), color="#756bb1", alpha=0.35, s=9, linewidth=0, zorder=3)
    ax.scatter(e_mu, i, s=34, facecolor="#dadaeb", edgecolor="#3f007d", lw=1.0, zorder=4,
               label="endpoint: Rest vs 48 h, same donors" if i == 0 else None)
    ax.scatter(m_mu, i, s=32, marker="^", facecolor="#756bb1", edgecolor="#3f007d", lw=0.8, zorder=4,
               label="intermediate: Rest vs 8 h, 8 h vs 48 h" if i == 0 else None)
    ax.scatter(w_mu, i, s=34, facecolor="#3f007d", edgecolor="#3f007d", lw=1.0, zorder=4,
               label="within state: donor pair A vs B" if i == 0 else None)
ax.set_yticks(range(len(FOCAL)))
ax.set_yticklabels([f"{n}\n({int(T.loc[T['regulator'] == n, 'census_reversals'].iloc[0])} reversals)" for n in FOCAL],
                   fontsize=6)
ax.set_ylim(len(FOCAL) - 0.45, -1.75)                      # CCNC on top; the band above it holds the legend
ax.set_xlim(0, 0.95)
ax.set_xlabel("map correlation, Pearson r")
ax.legend(loc="upper left", fontsize=5.6, frameon=False, borderaxespad=0.2, handletextpad=0.3)
ax.set_title("State rewiring gap and donor reproducibility", fontsize=7.6)
S.panel_tag(ax, "b", dx=-0.42, dy=1.1)

ax = fig.add_subplot(gs[1, 0])
d = SY.dropna(subset=["rho_state_Rest_Stim48hr", "rho_donor_Rest_Stim48hr"])
assert len(d) == pr["n"]
x, y = d["rho_donor_Rest_Stim48hr"], d["rho_state_Rest_Stim48hr"]
assert x.between(0, 1.3).all() and y.between(0, 1.3).all(), "panel c limits would hide points"
heavy = d["census_reversals"] >= 30
ax.scatter(x[~heavy], y[~heavy], s=9, color=P["CONC"], linewidth=0, label="other regulators")
ax.scatter(x[heavy], y[heavy], s=16, color=P["CORE"], linewidth=0, label="≥30 reversals")
ax.plot([0, 1.3], [0, 1.3], color=P["GREY"], lw=0.8, ls=(0, (3, 2)))
ax.set_xlim(0, 1.3); ax.set_ylim(0, 1.3)
# label positions (data units), each to the right of its point and clear of the diagonal
labels = {"CCNC": (0.72, 0.13), "AHR": (0.82, 0.24), "ARNT": (1.00, 0.36), "MED12": (1.05, 0.56), "TADA2B": (1.05, 0.76)}
for name, (tx, ty) in labels.items():
    r = d[d["regulator"] == name]
    assert len(r) == 1, name
    px, py = float(r["rho_donor_Rest_Stim48hr"].iloc[0]), float(r["rho_state_Rest_Stim48hr"].iloc[0])
    ax.plot([px, tx - 0.02], [py, ty], color=P["GREY"], lw=0.5)
    ax.text(tx, ty, name, fontsize=6, ha="left", va="center", color=P["INK"])
ax.set_xlabel("donor concordance (Rest–48 h shared map)")
ax.set_ylabel("state concordance, Rest vs 48 h")
mant, expo = f"{pr['wilcoxon_p']:.1e}".split("e")
ax.text(0.03, 0.97, f"{100 * pr['share_state_moves_more']:.0f}% of {pr['n']} below diagonal\n"
                    f"median {pr['median_rho_state']:.2f} vs {pr['median_rho_donor']:.2f}\n"
                    f"Wilcoxon $p$ = {mant} × 10$^{{{int(expo)}}}$",
        transform=ax.transAxes, ha="left", va="top", fontsize=6.2, color=P["INK"])
ax.legend(loc="upper left", bbox_to_anchor=(0.0, 0.80), fontsize=6, handletextpad=0.3, borderaxespad=0.3)
ax.set_title("State shift versus donor shift", fontsize=7.6)
S.panel_tag(ax, "c", dx=-0.2, dy=1.1)

ax = fig.add_subplot(gs[1, 1])
g = H.groupby(["class", "zbin"])[["n", "replicated", "specificity_replicated"]].sum()
bins = [0, 1, 2]; xt = ["<5", "5–8", "≥8"]
for cls, col, lab in (("specific", P["CORE"], "state-specific hits"), ("shared", P["GREY"], "shared hits")):
    rep = [100 * g.loc[(cls, b), "replicated"] / g.loc[(cls, b), "n"] for b in bins]
    spc = [100 * g.loc[(cls, b), "specificity_replicated"] / g.loc[(cls, b), "n"] for b in bins]
    ax.plot(bins, rep, color=col, lw=1.6, marker="o", ms=4, label=f"{lab}: replicated")
    ax.plot(bins, spc, color=col, lw=1.2, ls=(0, (3, 2)), marker="o", ms=3,
            label=f"{lab}: " + ("still state-specific" if cls == "specific" else "looked state-specific"))
bg = 100 * g.loc[("non_hit", 0), "replicated"] / g.loc[("non_hit", 0), "n"]
assert abs(100 * g.loc[("specific", 2), "replicated"] / g.loc[("specific", 2), "n"] - 82.46) < 0.05
ax.plot([-0.3, 2.3], [bg, bg], color=P["HAIR"], lw=1.0)
ax.text(2.3, bg + 2.0, f"background {bg:.1f}%", ha="right", va="bottom", fontsize=6, color=P["GREY"])
ax.set_xticks(bins); ax.set_xticklabels(xt); ax.set_xlim(-0.3, 2.3); ax.set_ylim(0, 100)
ax.set_xlabel("|$z$| in the discovery donor pair"); ax.set_ylabel("hits replicating in the other pair (%)")
ax.legend(loc="upper left", fontsize=5.8, handlelength=1.6, borderaxespad=0.3)
ax.set_title("Hit replication across donors", fontsize=7.6)
S.panel_tag(ax, "d", dx=-0.2, dy=1.1)

def assert_no_cross_text_collisions(fig) -> None:
    """figure_overlap_check works per axes; also test every visible text against every other, across panels."""
    from matplotlib.text import Text
    fig.canvas.draw(); rend = fig.canvas.get_renderer()
    boxes = [(t, t.get_window_extent(rend)) for t in fig.findobj(Text) if t.get_visible() and t.get_text().strip()]
    bad = []
    for (t1, b1), (t2, b2) in itertools.combinations(boxes, 2):
        w, h = min(b1.x1, b2.x1) - max(b1.x0, b2.x0), min(b1.y1, b2.y1) - max(b1.y0, b2.y0)
        if w > 0 and h > 0 and w * h > 1.0:
            bad.append(f"{t1.get_text()!r} x {t2.get_text()!r}")
    assert not bad, f"text collisions: {bad}"


assert_no_cross_text_collisions(fig)
ABOVE = {"a", "b", "c", "d"} | {a.get_title() for a in fig.axes}
assert_no_overlaps(fig, intentional=lambda kind, detail: kind == "text-outside" and detail in ABOVE)
for ext in ("pdf", "png", "jpg"):
    fig.savefig(ROOT / f"figures/FigS7.{ext}", dpi=300, facecolor="white", bbox_inches="tight",
                **({"pil_kwargs": {"quality": 95}} if ext == "jpg" else {}))
print(f"[figS7] wrote figures/FigS7.pdf ({len(rel)} regulators in panel a)")
