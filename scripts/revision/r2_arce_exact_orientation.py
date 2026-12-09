#!/usr/bin/env python3
"""R2 Major 3: do reversal edges reproduce their EXACT endpoint signs (orientation) in Arce et al.?

The R1 analysis (arce_matched_recurrence.py, level L1) counted a reversal edge as recurring when its two
Arce endpoint coefficients had opposite signs, in either orientation. The reviewer asks how many
reproduce the atlas orientation itself: Arce rest sign = atlas rest sign AND Arce 48 h sign = atlas
48 h sign.

Reuses arce_matched_recurrence.py unchanged (load(), the 2-D magnitude-and-precision matching and the
regulator-cluster bootstrap), and first reproduces its stored matched-arm result (234 reversals,
234 matched stable edges, 47.4% vs 21.4% opposite signs) before computing anything new.

Reported per dataset (Perturb-CITE-seq Teff, bulk):
  exact_orientation      share of reversal edges whose two Arce signs equal the atlas signs
  orientation_of_flips   among reversal edges with opposite Arce signs, the share in the atlas
                         orientation (50% if orientation were random among flips)
  stable_exact_signs     share of matched stable edges whose two Arce signs equal the atlas signs
                         (their own exact reproduction, shown for context, not as a null)
Intervals: 10,000 regulator-cluster bootstrap resamples.

Writes data/revision/r2_arce_exact_orientation.json
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import arce_matched_recurrence as A  # noqa: E402

ROOT = HERE.parents[1]
OUT = ROOT / "data/revision/r2_arce_exact_orientation.json"
STORED = ROOT / "data/revision/arce_matched_recurrence.json"


def ci(vals: np.ndarray) -> list[float]:
    return [float(x) for x in np.percentile(vals, [2.5, 97.5])]


def main() -> None:
    E = A.load()
    stored = json.loads(STORED.read_text())["datasets"]
    out = {"_what": "exact endpoint-sign (orientation) reproduction of atlas reversals in Arce et al.",
           "_inference": "regulator-cluster bootstrap, 10,000 resamples", "datasets": {}}
    for ds in ("perturbseq", "bulk"):
        d = E[E.arce_dataset == ds].copy()
        d["log_minmag"] = np.log10(d.minmag.clip(lower=1e-4))          # as arce_matched_recurrence.main
        d["log_se_weak"] = np.log10(d.se_weak.clip(lower=1e-4))
        for c in ("log_minmag", "log_se_weak"):
            d[c] = (d[c] - d[c].mean()) / d[c].std(ddof=0)
        same_r = np.sign(d.arce_effect_rest) == np.sign(d.our_lfc_Rest)
        same_s = np.sign(d.arce_effect_stim) == np.sign(d.our_lfc_Stim48hr)
        d["exact"] = same_r & same_s
        # the exported dir-match flag must be exactly this definition
        assert (d.exact.astype(int) == d.arce_dir_match.astype(int)).all(), "arce_dir_match is not exact-sign"
        rev = d[d.kind == "rev"]
        # a reversal reproducing both signs has opposite Arce signs by construction
        assert (rev.exact <= rev.arce_flip).all()

        m2 = A.match2d(d)
        mr, ms = m2[m2.kind == "rev"], m2[m2.kind == "stable"]
        st = stored[ds]["matched_magnitude_and_se"]
        assert (len(mr), len(ms)) == (st["n_rev"], st["n_stable"]), "matching not reproduced"
        assert abs(mr.arce_flip.mean() - st["rev_rate"]) < 1e-12 and abs(ms.arce_flip.mean() - st["stable_rate"]) < 1e-12

        entry = {"n_edges": int(len(d)), "n_regulators": int(d.regulator.nunique()),
                 "reproduced_R1_matched": {"n_rev": int(len(mr)), "rev_opposite_rate": float(mr.arce_flip.mean()),
                                           "stable_opposite_rate": float(ms.arce_flip.mean())}}
        for arm_name, rv, sv in (("all_edges", rev, d[d.kind == "stable"]), ("matched", mr, ms)):
            flips = rv[rv.arce_flip]
            a = {"n_rev": int(len(rv)), "rev_opposite_signs": int(rv.arce_flip.sum()),
                 "rev_exact_orientation": int(rv.exact.sum()),
                 "rev_exact_orientation_rate": float(rv.exact.mean()),
                 "rev_flips_in_atlas_orientation_share": float(flips.exact.mean()) if len(flips) else None,
                 "rev_flips_orientation_binom_p_vs_0.5": float(stats.binomtest(int(flips.exact.sum()), len(flips),
                                                                                0.5).pvalue) if len(flips) else None,
                 "n_stable": int(len(sv)), "stable_exact_signs_rate": float(sv.exact.mean()),
                 "positive_to_negative": {"n": int((rv.our_lfc_Rest > 0).sum()),
                                          "exact": int((rv.exact & (rv.our_lfc_Rest > 0)).sum())},
                 "negative_to_positive": {"n": int((rv.our_lfc_Rest < 0).sum()),
                                          "exact": int((rv.exact & (rv.our_lfc_Rest < 0)).sum())}}
            if rv.regulator.nunique() >= 3:
                a["rev_exact_orientation_rate_ci"] = ci(A.cluster_boot(rv, lambda x: float(x.exact.mean()), seed=21))
                a["rev_flips_in_atlas_orientation_share_ci"] = ci(A.cluster_boot(
                    flips, lambda x: float(x.exact.mean()) if len(x) else np.nan, seed=22))
            entry[arm_name] = a
        out["datasets"][ds] = entry
        m = entry["matched"]
        print(f"{ds}: matched {m['n_rev']} reversals: {m['rev_exact_orientation']} exact orientation "
              f"({m['rev_exact_orientation_rate']:.3f}); flips in atlas orientation "
              f"{m['rev_flips_in_atlas_orientation_share']:.3f}; stable exact {m['stable_exact_signs_rate']:.3f}")
    OUT.write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
