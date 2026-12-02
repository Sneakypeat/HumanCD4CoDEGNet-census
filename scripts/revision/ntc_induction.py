#!/usr/bin/env python3
"""Per-target activation induction measured on the atlas's own non-targeting cells (A2 follow-up).

Reviewer 2's blunting mechanism is target-specific: a knockdown that delays activation reads LOW
at 48 hours on activation-INDUCED genes and HIGH on activation-REPRESSED genes. Testing it needs
each target's induction, and the cleanest source is the control cells of this same atlas, in the
same donors, under the same scaling, rather than an external dataset.

induction(gene) = mean over donors of log2( NTC mean CP10K at 48 h / NTC mean CP10K at rest )

A gene with zero control expression in either state in any donor is not estimable and is NaN.

Writes ntc_induction.tsv (target_ensg, induction, n_donors)
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from activation_blunting import DONORS, load_shard  # noqa: E402  same loader, same asserts


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--work", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    work = Path(a.work)

    ref, per_donor = None, []
    for donor in DONORS:
        m = {}
        for state in ("Rest", "Stim48hr"):
            sh = load_shard(work, donor, state)
            if ref is None:
                ref = sh["genes"]
            assert np.array_equal(sh["genes"], ref), f"{donor}_{state} gene order differs"
            ntc = np.flatnonzero(sh["is_ntc"])
            m[state] = sh["scaled"][ntc].sum(axis=(0, 1)) / sh["counts"][ntc].sum()
            del sh
        with np.errstate(divide="ignore", invalid="ignore"):
            lr = np.log2(m["Stim48hr"] / m["Rest"])
        lr[(m["Stim48hr"] <= 0) | (m["Rest"] <= 0)] = np.nan
        per_donor.append(lr)
        print(f"[{donor}] estimable genes {int(np.isfinite(lr).sum())}/{len(lr)}", flush=True)

    M = np.stack(per_donor, axis=0)
    n = np.isfinite(M).sum(axis=0)
    with np.errstate(invalid="ignore"):
        ind = np.nanmean(M, axis=0)
    ind[n < len(DONORS)] = np.nan
    pd.DataFrame({"target_ensg": ref, "induction": ind, "n_donors": n}).to_csv(a.out, sep="\t", index=False)
    print(f"wrote {a.out}: {int(np.isfinite(ind).sum())} genes estimable in all four donors")


if __name__ == "__main__":
    main()
