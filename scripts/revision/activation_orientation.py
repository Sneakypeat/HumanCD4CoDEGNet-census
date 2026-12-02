#!/usr/bin/env python3
"""A2, target-level part: can activation blunting produce the orientation-induction alignment?

Reviewer 2 names a specific mechanism. A knockdown that delays activation reads LOW at 48 h on an
activation-induced gene and HIGH on an activation-repressed gene, whatever it did at rest. That
yields "lost" reversals (rest > 0, 48 h < 0) on induced targets and "gained" reversals on repressed
targets, which is the alignment the manuscript reports as biology.

The mechanism carries a dose. It can only act through a regulator that changes activation, so:

  * the alignment should be STRONGEST for the most blunting regulators (activation score < 0);
  * it should be ABSENT for regulators whose knockdown leaves activation unchanged (score ~ 0);
  * and it should REVERSE for regulators whose knockdown accelerates activation (score > 0), since
    accelerated cells read HIGH on induced genes and the mechanism then predicts gained reversals.

So the test is the alignment within strata of the regulator's own activation score, measured on
the same atlas: activation score from activation_blunting.py, target induction from the
non-targeting cells (ntc_induction.py). If the alignment is as strong among activation-neutral
regulators as among blunting ones, blunting cannot be what produces it for those regulators.

Inference is a bootstrap over REGULATORS, because a regulator's reversals share its knockdown.

Reads   data/census/census_master_edges.csv.gz
        data/revision/activation_blunting.per_regulator.csv
        data/revision/ntc_induction.tsv
Writes  data/revision/activation_orientation.json
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[2]
RD = ROOT / "data"
OUT = RD / "revision/activation_orientation.json"
N_BOOT = 5000
NEUTRAL = 0.05          # |score| < 0.05: fewer than 5 points of cells moved between the extremes
SEED = 20261124


def boot_rate(df: pd.DataFrame, col: str, rng) -> list[float]:
    regs = df.regulator.unique()
    by = {r: df.loc[df.regulator == r, col].to_numpy() for r in regs}
    vals = []
    for _ in range(N_BOOT):
        pick = rng.choice(regs, size=len(regs), replace=True)
        x = np.concatenate([by[r] for r in pick])
        vals.append(x.mean())
    return [float(v) for v in np.percentile(vals, [2.5, 97.5])]


def main() -> None:
    rng = np.random.default_rng(SEED)
    E = pd.read_csv(RD / "census/census_master_edges.csv.gz",
                    usecols=["regulator", "target_ensg", "kind", "direction", "is_self"])
    R = E[(E.kind == "rev") & ~E.is_self.astype(bool)].copy()
    assert len(R) == 4379
    A = pd.read_csv(RD / "revision/activation_blunting.per_regulator.csv")[["gene", "act_score_Stim48hr"]]
    I = pd.read_csv(RD / "revision/ntc_induction.tsv", sep="\t")
    R = R.merge(A.rename(columns={"gene": "regulator", "act_score_Stim48hr": "score"}),
                on="regulator", how="left", validate="many_to_one")
    R = R.merge(I[["target_ensg", "induction"]], on="target_ensg", how="left", validate="many_to_one")
    n0 = len(R)
    R = R[R.score.notna() & R.induction.notna() & (R.induction != 0)].copy()
    R["lost"] = (R.direction == "lost_on_activation").astype(int)
    R["induced"] = (R.induction > 0).astype(int)
    # aligned = the orientation blunting would produce: lost on induced, gained on repressed
    R["aligned"] = (R.lost == R.induced).astype(int)

    out = {"_what": "orientation-induction alignment within strata of regulator activation score",
           "_prediction_if_blunting": ("alignment strongest for score < 0, absent near 0, "
                                       "reversed for score > 0"),
           "n_reversals_analysed": int(len(R)), "n_reversals_dropped": int(n0 - len(R)),
           "neutral_band": NEUTRAL}

    out["overall"] = {"alignment": float(R.aligned.mean()), "n": int(len(R)),
                      "n_regulators": int(R.regulator.nunique()),
                      "boot_ci": boot_rate(R, "aligned", rng)}

    strata = {"blunting (score < -0.05)": R[R.score < -NEUTRAL],
              "neutral (|score| < 0.05)": R[R.score.abs() < NEUTRAL],
              "accelerating (score > 0.05)": R[R.score > NEUTRAL]}
    out["strata"] = {}
    for name, d in strata.items():
        if len(d) == 0:
            continue
        rec = {"alignment": float(d.aligned.mean()), "n_reversals": int(len(d)),
               "n_regulators": int(d.regulator.nunique()),
               "score_range": [float(d.score.min()), float(d.score.max())]}
        if d.regulator.nunique() >= 5:
            rec["boot_ci"] = boot_rate(d, "aligned", rng)
        out["strata"][name] = rec

    # the neutral band is a choice; the conclusion must not depend on it
    out["neutral_band_sensitivity"] = {}
    for band in (0.02, 0.03, 0.05, 0.08):
        d = R[R.score.abs() < band]
        if d.regulator.nunique() >= 5:
            out["neutral_band_sensitivity"][str(band)] = {
                "alignment": float(d.aligned.mean()), "n_reversals": int(len(d)),
                "n_regulators": int(d.regulator.nunique()), "boot_ci": boot_rate(d, "aligned", rng)}

    # dose: does alignment rise as the regulator blunts activation more? per-regulator, so each
    # regulator counts once, weighted by nothing
    pr = R.groupby("regulator").agg(score=("score", "first"), alignment=("aligned", "mean"),
                                    n=("aligned", "size"))
    pr5 = pr[pr.n >= 5]
    rho = stats.spearmanr(pr5.score, pr5.alignment)
    out["dose_response_per_regulator"] = {
        "_prediction_if_blunting": "negative rho: more blunting (lower score), more alignment",
        "n_regulators_with_ge5_reversals": int(len(pr5)),
        "spearman_rho": float(rho.statistic), "p": float(rho.pvalue)}

    OUT.write_text(json.dumps(out, indent=1))
    print(f"overall alignment {out['overall']['alignment']:.3f} {out['overall']['boot_ci']} "
          f"on {out['overall']['n']} reversals, {out['overall']['n_regulators']} regulators")
    for name, v in out["strata"].items():
        print(f"  {name:28s} {v['alignment']:.3f} {v.get('boot_ci')}  "
              f"n={v['n_reversals']} reversals, {v['n_regulators']} regulators")
    d = out["dose_response_per_regulator"]
    print(f"dose: rho={d['spearman_rho']:.3f} p={d['p']:.3g} over {d['n_regulators_with_ge5_reversals']} regulators")
    for band, v in out["neutral_band_sensitivity"].items():
        print(f"  neutral |score| < {band}: {v['alignment']:.3f} {[round(x, 3) for x in v['boot_ci']]}  "
              f"n={v['n_reversals']}, {v['n_regulators']} regulators")


if __name__ == "__main__":
    main()
