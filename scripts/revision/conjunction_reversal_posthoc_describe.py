#!/usr/bin/env python3
"""A1f, post hoc description (added 4 December 2026 after the A1f result was seen; not part of the design).

Why so few census reversals pass the conjunction test: compares the weaker endpoint |z| of the 4,379
reversals with that of the 79,110 stable census edges, and counts edges whose weaker endpoint exceeds the
|z| that the realised BH threshold required. Descriptive only; no new test and no change to A1f.

Reads  data/revision/conjunction_reversal_edges.csv.gz (A1f output) and the census edge table.
Writes data/revision/conjunction_reversal_posthoc_describe.json
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm

ROOT = Path(__file__).resolve().parents[2]
EDGES = ROOT / "data/revision/conjunction_reversal_edges.csv.gz"
CENSUS = ROOT / "data/census/census_master_edges.csv.gz"
OUT = ROOT / "data/revision/conjunction_reversal_posthoc_describe.json"
QS = (0.1, 0.25, 0.5, 0.75, 0.9, 0.99)
CUTS = (3.0, 4.0, 5.0)


def summary(w: np.ndarray, z_star: float) -> dict:
    return {"n": int(len(w)), "quantiles": {str(q): float(np.quantile(w, q)) for q in QS},
            **{f"weaker_abs_z_gt_{c}": int((w > c).sum()) for c in CUTS},
            "weaker_abs_z_ge_threshold": int((w >= z_star).sum())}


def main() -> None:
    E = pd.read_csv(EDGES)
    cen = pd.read_csv(CENSUS)
    cen = cen[~cen["is_self"].astype(bool)]
    assert len(E) == 4379 and len(cen) == 83489
    disc = E[E["disc_BH_q<0.1"]]
    # each endpoint must reach one-sided p <= p_conj / 2 at the largest discovered p_conj
    p_max = float(disc["p_conj"].max())
    z_star = float(norm.isf(p_max / 2))
    w_rev = np.minimum(E["z_Rest"].abs(), E["z_Stim48hr"].abs()).to_numpy()
    st = cen[cen["kind"] == "stable"]
    w_st = np.minimum((st["lfc_Rest"] / st["se_Rest"]).abs(), (st["lfc_Stim48"] / st["se_Stim48"]).abs()).to_numpy()
    assert len(w_st) == 79110
    out = {"_what": "A1f post hoc description: weaker endpoint |z| of census reversals versus stable edges",
           "status": "post hoc, descriptive; computed after the A1f result was seen",
           "largest_discovered_p_conj": p_max,
           "endpoint_abs_z_needed_at_that_threshold": z_star,
           "reversals": summary(w_rev, z_star), "stable_edges": summary(w_st, z_star),
           "discovered_edges": disc[["regulator", "target", "direction", "lfc_Rest", "lfc_Stim48", "z_Rest",
                                     "z_Stim48hr", "q_BH", "q_BY", "in_532", "in_100"]].to_dict("records")}
    OUT.write_text(json.dumps(out, indent=1, default=lambda o: o.item() if isinstance(o, np.generic) else str(o)))
    print(json.dumps(out, indent=1, default=lambda o: o.item() if isinstance(o, np.generic) else str(o)))


if __name__ == "__main__":
    main()
