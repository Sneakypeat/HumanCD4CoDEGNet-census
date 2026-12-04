#!/usr/bin/env python3
"""Upper bound on the share of reversal calls that do not reproduce like real effects (R2.1 follow-up).

Input: data/revision/holdout_attrition_matched_pairs.csv.gz (holdout_attrition.py): every
reversal called in one donor pair, matched 1:1 within fold and regulator to a stable edge on the size
and standard error of its weaker endpoint, with both endpoints' signs in the held-out pair.

Two readings, both assuming that genuine reversals re-occur in the held-out pair as often as their
matched stable edges (same size, same precision):

1. Both-endpoint reading (as stored in holdout_attrition.json, "two_class_reading"): a mislabelled
   reversal shows both held-out signs at rate x, with x = 0.25 if both signs are random.
       genuine = (r - x) / (s - x)
   where r and s are the rates at which reversals and matched stable edges show both signs.

2. Per-endpoint reading, the noise model of Reviewer 2: a false reversal comes from one false call,
   at rest or at 48 h, whose sign is random (0.5), while its other endpoint is a real effect. Using the
   rate at which each endpoint's sign recurs, separately for reversals (q) and matched stable edges (p):
       f_rest = (p_rest - q_rest) / (p_rest - 0.5),  f_48h = (p_48h - q_48h) / (p_48h - 0.5)
   and the non-reproducing share is f_rest + f_48h (a reversal is assumed false at most at one end).

Both are upper bounds on the false share: genuine reversals that are less reproducible than stable
edges of the same size (donor- or state-specific effects) are counted as non-reproducing. They apply
to reversals called in one donor pair, with half the donors, which are noisier than census calls made
on all four donors. Intervals resample regulators (2,000 draws).

Writes data/revision/holdout_mixture_bound.json
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
IN = ROOT / "data/revision/holdout_attrition_matched_pairs.csv.gz"
STORED = ROOT / "data/revision/holdout_attrition.json"
OUT = ROOT / "data/revision/holdout_mixture_bound.json"
SEED, N_BOOT = 20261203, 2000


def rates(df: pd.DataFrame) -> dict:
    rev, sta = df[df.kind == "rev"], df[df.kind == "stable"]
    out = {}
    for lab, d in (("rev", rev), ("stable", sta)):
        rest = (np.sign(d.lfc_Rest_test) == d.sRT)
        stim = (np.sign(d.lfc_Stim48hr_test) == d.sST)
        out[lab] = {"both": float((rest & stim).mean()), "rest": float(rest.mean()), "stim": float(stim.mean())}
    return out


def bounds(rt: dict) -> dict:
    r, s = rt["rev"]["both"], rt["stable"]["both"]
    f_rest = (rt["stable"]["rest"] - rt["rev"]["rest"]) / (rt["stable"]["rest"] - 0.5)
    f_stim = (rt["stable"]["stim"] - rt["rev"]["stim"]) / (rt["stable"]["stim"] - 0.5)
    return {
        "nonrepro_both_endpoint_x025": 1 - (r - 0.25) / (s - 0.25),
        "nonrepro_both_endpoint_x0": 1 - r / s,
        "nonrepro_per_endpoint_rest": f_rest,
        "nonrepro_per_endpoint_48h": f_stim,
        "nonrepro_per_endpoint_total": f_rest + f_stim,
    }


def main() -> None:
    df = pd.read_csv(IN)
    df = df[df.measured.astype(bool)]
    assert set(df.kind) == {"rev", "stable"}
    n_rev, n_sta = int((df.kind == "rev").sum()), int((df.kind == "stable").sum())
    assert n_rev == n_sta, (n_rev, n_sta)                      # 1:1 matched pairs
    stored = json.loads(STORED.read_text())
    rt = rates(df)
    # reproduce the stored unconditional rates and two-class reading before extending them
    inst = stored["instance_level"]
    assert abs(rt["rev"]["both"] - inst["reversals_with_a_match"]["both_signs_match_among_measured_unconditional"]) < 5e-4
    assert abs(rt["stable"]["both"] - inst["matched_stable"]["both_signs_match_among_measured_unconditional"]) < 5e-4
    b = bounds(rt)
    assert abs((1 - b["nonrepro_both_endpoint_x025"]) - stored["two_class_reading"]["genuine_fraction_if_x_0.25"]) < 5e-3
    rng = np.random.default_rng(SEED)
    regs = df.regulator_id.unique()
    groups = {g: d for g, d in df.groupby("regulator_id")}
    boot = []
    for _ in range(N_BOOT):
        pick = rng.choice(regs, size=len(regs), replace=True)
        boot.append(bounds(rates(pd.concat([groups[g] for g in pick], ignore_index=True))))
    ci = {k: [float(np.quantile([x[k] for x in boot], q)) for q in (0.025, 0.975)] for k in b}
    out = {
        "_what": "upper bound on non-reproducing share of donor-pair reversal calls, from matched held-out recurrence",
        "input": str(IN.relative_to(ROOT)), "seed": SEED, "n_boot": N_BOOT,
        "n_pairs": n_rev, "n_regulators": int(len(regs)),
        "rates": rt, "estimates": b, "ci95_regulator_bootstrap": ci,
        "assumptions": [
            "genuine reversals re-occur like their matched stable edges (same weaker-endpoint size and SE)",
            "both-endpoint reading: a mislabelled reversal shows both signs at x (0.25 = both random; 0 = never)",
            "per-endpoint reading: a false reversal has one false call with a random sign; its other end is real",
            "applies to calls made in one donor pair (two donors), not to census calls made on all four donors",
        ],
    }
    OUT.write_text(json.dumps(out, indent=1))
    print(f"pairs {n_rev}, regulators {len(regs)}")
    print("rates", json.dumps(rt))
    for k, v in b.items():
        print(f"{k}: {v:.3f}  (95% {ci[k][0]:.3f} to {ci[k][1]:.3f})")


if __name__ == "__main__":
    main()
