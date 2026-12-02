#!/usr/bin/env python3
"""Supplementary Figure S6: mechanistic dissection of sign reversals (M22-M24).

a  M22, direct binding: share of edges bound by the regulator's own ChIP-seq (primary T cells, +/-5 kb)
   for reversing and stable edges of five transcription factors, with the pooled odds ratio.
b  M23, timing model: share of reversals whose orientation the kinetic model predicts, against
   regulator-label (Null A) and trajectory-shape (Null B) shuffles.
c  M23, timing model: excess reversal rate among edges predicted to flip, against the same nulls.
d  M24, promoter architecture: odds ratios for TATA box and absence of a CpG island at reversing
   versus stable targets, co-activators (CCNC and six SAGA subunits) and all other regulators.
e  M24, induction: peak 0-48 h induction of reversing and stable targets in GSE140244.
Every printed number is asserted against data/mechanism/*.json.

Outputs figures/FigS6.{pdf,png}
"""
from __future__ import annotations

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

M = ROOT / "data/mechanism"
m22 = json.loads((M / "m22_direct_binding.json").read_text())
m23 = json.loads((M / "m23_timing_model.json").read_text())
m24x = json.loads((M / "m24_extension.json").read_text())
m24 = json.loads((M / "m24_coactivator_promoter.json").read_text())
nulls = np.load(M / "m23_timing_model_nulls.npz")
COACT = m24["regulators"]

# the figure must not outlive the numbers it was built from
pr = m22["primary"]
assert abs(pr["mh_or"] - 0.8033) < 5e-4 and abs(pr["perm_p_two_sided"] - 0.335) < 1e-3
st = m23["statistics"]
assert abs(st["P2_orientation_concordance"]["observed"] - 0.6338) < 5e-4
assert abs(st["P1_excess_reversal_rate"]["observed"] - 0.01826) < 5e-5
assert np.allclose(nulls["observed"], [st["P1_excess_reversal_rate"]["observed"],
                                       st["P2_orientation_concordance"]["observed"]])
t2 = m24x["tier2_interaction"]
assert abs(t2["no_CGI"]["interaction_or"] - 1.594) < 1e-3 and abs(t2["no_CGI"]["p_two_sided"] - 0.0304) < 1e-3

P = S.PAL
S.setup(scale=0.82)
fig = plt.figure(figsize=(7.2, 5.6), facecolor="white")
gs = fig.add_gridspec(2, 6, hspace=0.62, wspace=1.15, left=0.075, right=0.985, top=0.93, bottom=0.085)

# ---- a: binding ----
ax = fig.add_subplot(gs[0, 0:2])
tfs = list(m22["per_tf_descriptive"])
rows = [(tf, d["bound_rev"] / d["reversals"], d["bound_stable"] / d["stable"]) for tf, d in m22["per_tf_descriptive"].items()]
rows.append(("pooled", pr["bound_share_reversal"], pr["bound_share_stable"]))
y = np.arange(len(rows))[::-1]
ax.barh(y + 0.19, [100 * r[1] for r in rows], height=0.36, color=P["CORE"], label="reversing")
ax.barh(y - 0.19, [100 * r[2] for r in rows], height=0.36, color=P["CONC"], label="stable")
ax.set_yticks(y); ax.set_yticklabels([("CBFB (RUNX1)" if r[0] == "CBFB" else r[0]) for r in rows])
ax.set_xlabel("edges bound by the regulator (%)")
ax.set_xlim(0, 100)
ax.legend(loc="lower right", fontsize=6.2, handlelength=1.0, borderaxespad=0.2)
lo, hi = pr["bootstrap_ci95"]
ax.text(0.98, 0.98, f"OR {pr['mh_or']:.2f} ({lo:.2f}–{hi:.2f})\n$p$ = {pr['perm_p_two_sided']:.2f}",
        transform=ax.transAxes, ha="right", va="top", fontsize=6.3, color=P["INK"])
ax.set_title("Direct binding", fontsize=8)
S.panel_tag(ax, "a", dx=-0.32, dy=1.12)


def null_panel(ax, k, obs, xlabel, title, scale):
    for arr, col, lab in ((nulls["nullA"][:, k], P["GREY"], "regulator labels shuffled"),
                          (nulls["nullB"][:, k], P["HL"], "trajectory shapes shuffled")):
        ax.hist(arr * scale, bins=40, color=col, alpha=0.75, label=lab, density=True)
    top = ax.get_ylim()[1]
    lo = min(nulls["nullA"][:, k].min(), nulls["nullB"][:, k].min()) * scale
    hi = max(nulls["nullA"][:, k].max(), nulls["nullB"][:, k].max(), obs) * scale
    ax.set_xlim(lo - 0.05 * (hi - lo), hi + 0.22 * (hi - lo))
    ax.plot([obs * scale, obs * scale], [0, top * 1.02], color=P["LOST"], lw=1.6)
    ax.set_ylim(0, top * 1.45)
    ax.text(obs * scale, top * 1.06, f"observed\n{obs * scale:.1f}", ha="center", va="bottom",
            fontsize=6.2, color=P["LOST"])
    ax.set_xlabel(xlabel); ax.set_yticks([]); ax.set_ylabel("null density")
    ax.set_title(title, fontsize=8)


ax = fig.add_subplot(gs[0, 2:4])
null_panel(ax, 1, st["P2_orientation_concordance"]["observed"], "reversals with predicted orientation (%)",
           "Timing model: orientation", 100)
ax.legend(loc="upper left", fontsize=5.6, handlelength=1.0, borderaxespad=0.2)
S.panel_tag(ax, "b", dx=-0.12, dy=1.12)

ax = fig.add_subplot(gs[0, 4:6])
null_panel(ax, 0, st["P1_excess_reversal_rate"]["observed"],
           "excess reversal rate, predicted flip (pp)", "Timing model: occurrence", 100)
S.panel_tag(ax, "c", dx=-0.12, dy=1.12)

# ---- d: promoter odds ratios ----
ax = fig.add_subplot(gs[1, 0:3])
items = [("no CpG island", "no_CGI"), ("TATA box", "TATA")]
ylab, ypos = [], []
for i, (lab, k) in enumerate(items):
    d = t2[k]
    for j, (grp, orv, ci, col) in enumerate((("CCNC + SAGA", d["or_coactivators"], d["ci95_coactivators"], P["CORE"]),
                                             ("other regulators", d["or_other_regulators"], d["ci95_other_regulators"], P["GREY"]))):
        yy = 3 * (len(items) - 1 - i) + (1 - j)
        ax.plot(ci, [yy, yy], color=col, lw=1.4)
        ax.scatter([orv], [yy], color=col, s=26, zorder=3)
        ylab.append(f"{lab}, {grp}"); ypos.append(yy)
    ax.text(2.55, 3 * (len(items) - 1 - i) + 0.5, f"interaction\nOR {d['interaction_or']:.2f}\n$p$ = {d['p_two_sided']:.2f}",
            ha="left", va="center", fontsize=6.0, color=P["INK"])
ax.plot([1, 1], [-0.8, 4.8], color=P["HAIR"], lw=0.9, ls=(0, (3, 2)))
ax.set_yticks(ypos); ax.set_yticklabels(ylab)
ax.set_xlim(0.6, 3.35); ax.set_ylim(-0.8, 4.8)
ax.set_xlabel("odds ratio, reversing vs stable targets")
ax.set_title("Promoter architecture", fontsize=8)
S.panel_tag(ax, "d", dx=-0.62, dy=1.12)

# ---- e: induction burst ----
ax = fig.add_subplot(gs[1, 3:6])
e = pd.read_csv(ROOT / "data/census/census_master_edges.csv.gz", usecols=["regulator", "target_ensg", "is_self", "kind"])
e = e[~e["is_self"]].merge(pd.read_csv(M / "m24_target_promoter_features.tsv", sep="\t"),
                           left_on="target_ensg", right_on="ensg", how="inner")
groups = [("CCNC + SAGA", e["regulator"].isin(COACT)), ("other regulators", ~e["regulator"].isin(COACT))]
data, pos, cols = [], [], []
for g, (lab, m) in enumerate(groups):
    for j, kind in enumerate(("rev", "stable")):
        v = e.loc[m & e["kind"].eq(kind), "burst"].to_numpy()
        data.append(v); pos.append(3 * g + j); cols.append(P["CORE"] if kind == "rev" else P["CONC"])
co = m24["primary"]["burst"]; ot = m24x["tier1"]["non_coactivator_regulators"]["burst_rev_vs_stable_mean"]
assert abs(np.mean(data[0]) - co["reversal_mean"]) < 1e-9 and abs(np.mean(data[1]) - co["stable_mean"]) < 1e-9
assert abs(np.mean(data[2]) - ot[0]) < 1e-9 and abs(np.mean(data[3]) - ot[1]) < 1e-9
bp = ax.boxplot(data, positions=pos, widths=0.75, patch_artist=True, showfliers=False,
                medianprops=dict(color=P["INK"], lw=1.0))
for patch, c in zip(bp["boxes"], cols):
    patch.set_facecolor(c); patch.set_edgecolor(P["INK"]); patch.set_linewidth(0.6)
ax.set_xticks([0.5, 3.5]); ax.set_xticklabels([g[0] for g in groups])
ax.set_ylabel("peak induction, 0–48 h ($\\log_2$)")
ax.set_ylim(-1.5, 6.2)
d1 = co["reversal_mean"] - co["stable_mean"]; d2 = ot[0] - ot[1]
ax.text(0.5, 5.85, f"+{d1:.2f}", ha="center", va="top", fontsize=6.4, color=P["INK"])
ax.text(3.5, 5.85, f"+{d2:.2f}", ha="center", va="top", fontsize=6.4, color=P["INK"])
from matplotlib.patches import Patch  # noqa: E402
ax.legend(handles=[Patch(color=P["CORE"], label="reversing"), Patch(color=P["CONC"], label="stable")],
          loc="upper center", fontsize=6.2, handlelength=1.0, borderaxespad=0.2)
ax.set_title("Induction of reversing targets", fontsize=8)
S.panel_tag(ax, "e", dx=-0.16, dy=1.12)

ABOVE = {"a", "b", "c", "d", "e"} | {a.get_title() for a in fig.axes}
assert_no_overlaps(fig, intentional=lambda kind, detail: kind == "text-outside" and detail in ABOVE)
for ext in ("pdf", "png"):
    fig.savefig(ROOT / f"figures/FigS6.{ext}", dpi=300, facecolor="white", bbox_inches="tight")
print("[figS6] wrote figures/FigS6.pdf")
