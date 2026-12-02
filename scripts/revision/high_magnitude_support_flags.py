#!/usr/bin/env python3
"""Per-reversal support flags for the high-magnitude candidate subsets (CSBJ revision, R2.2 and R3.1).

Decision 6B / modified 7b (25 November 2026): the 532 / 100 subsets stay defined by magnitude
alone (weaker endpoint |log2FC| > 0.5 / > 1.0). Guide agreement and mixed-model support are
reported beside them, per edge, and are not used to redefine them. Both checks reuse the
discovery data (the census pools both guides' cells and all four donors), so they are additional
support, not independent validation.

Inputs (all written by earlier scripts, read only):
  data/census/census_master_edges.csv.gz              census, 4,379 non-self reversals
  data/revision/guide_level_holdout_census_edges.csv.gz   B4, guide_level_holdout.py
  data/revision/interaction_mixed_model_edges.csv.gz      B9, interaction_mixed_model_fit.R

Flags, one row per census reversal:
  guide_evaluable          both guides fitted in both states (B4 `both_avail`)
  guide_both_agree         each guide alone shows both endpoint signs (B4 `repro_both`); NA if not evaluable
  mm_fit_available         mixed model estimable (B9 `status == "ok"`)
  mm_supported             q_inter < 0.05 with the interaction in the reversal's direction; NA if no fit
  both_checks_supported    guide_both_agree and mm_supported both True
A reversal without mm support is "not supported by the mixed-model check": either no fit is
available or the fit did not pass. Neither category on its own establishes donor heterogeneity.

Writes data/revision/high_magnitude_support.json and high_magnitude_support_edges.csv.gz
Usage: python3 scripts/revision/high_magnitude_support_flags.py
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
REV = ROOT / "data" / "revision"
KEY = ["regulator", "target_ensg"]


def load_census() -> pd.DataFrame:
    E = pd.read_csv(ROOT / "data/census/census_master_edges.csv.gz")
    E = E[~E.is_self.astype(bool)]
    assert len(E) == 83489, len(E)
    R = E[E.kind == "rev"].copy()
    assert len(R) == 4379, len(R)
    R["weaker_abs_lfc"] = np.minimum(R.lfc_Rest.abs(), R.lfc_Stim48.abs())
    assert not R.duplicated(KEY).any(), "census reversal key not unique"
    return R[["regulator", "target", "target_ensg", "lfc_Rest", "lfc_Stim48", "weaker_abs_lfc"]]


def load_guide() -> pd.DataFrame:
    G = pd.read_csv(REV / "guide_level_holdout_census_edges.csv.gz",
                    usecols=KEY + ["kind", "both_avail", "repro_both"])
    G = G[G.kind == "rev"].drop(columns="kind")
    assert not G.duplicated(KEY).any(), "guide table key not unique"
    G["guide_evaluable"] = G.both_avail.astype(bool)
    G["guide_both_agree"] = G.repro_both.where(G.guide_evaluable).astype("boolean")
    return G[KEY + ["guide_evaluable", "guide_both_agree"]]


def load_mixed_model() -> pd.DataFrame:
    M = pd.read_csv(REV / "interaction_mixed_model_edges.csv.gz",
                    usecols=KEY + ["kind", "status", "inter", "q_inter", "lfc_Rest", "lfc_Stim48"])
    M = M[M.kind == "rev"]
    assert len(M) == 4379 and not M.duplicated(KEY).any(), "mixed-model reversal set"
    ok = M.status == "ok"
    right = np.sign(M.inter) == np.sign(M.lfc_Stim48 - M.lfc_Rest)   # same rule as the B9 verify
    supported = ok & (M.q_inter < 0.05) & right
    out = M[KEY].copy()
    out["mm_fit_available"] = ok.to_numpy()
    out["mm_supported"] = pd.array(np.where(ok, supported, pd.NA), dtype="boolean")
    out["mm_q_inter"] = M.q_inter.to_numpy()
    assert int(supported.sum()) == 4067, int(supported.sum())        # published B9 headline
    return out


def subset_counts(T: pd.DataFrame, thr: float) -> dict:
    s = T[T.weaker_abs_lfc > thr]
    mm_ok = s.mm_fit_available
    return {
        "n": int(len(s)),
        "guide_evaluable": int(s.guide_evaluable.sum()),
        "guide_both_agree": int(s.guide_both_agree.fillna(False).sum()),
        "mm_supported": int(s.mm_supported.fillna(False).sum()),
        "mm_not_supported_no_fit": int((~mm_ok).sum()),
        "mm_not_supported_fit_did_not_pass": int((mm_ok & ~s.mm_supported.fillna(False)).sum()),
        "both_checks_supported": int(s.both_checks_supported.sum()),
    }


def main() -> None:
    R = load_census()
    T = (R.merge(load_guide(), on=KEY, how="left", validate="one_to_one")
          .merge(load_mixed_model(), on=KEY, how="left", validate="one_to_one"))
    assert len(T) == 4379
    T["guide_evaluable"] = T.guide_evaluable.astype("boolean").fillna(False).astype(bool)
    assert T.mm_fit_available.notna().all(), "a reversal is missing from the mixed-model table"
    T["both_checks_supported"] = (T.guide_both_agree.fillna(False)
                                  & T.mm_supported.fillna(False)).astype(bool)

    out = {"_what": "guide-agreement and mixed-model support flags for the high-magnitude "
                    "candidate subsets; additional support, not independent validation",
           "all_reversals": subset_counts(T, -np.inf),
           "weaker_endpoint_gt_0.5": subset_counts(T, 0.5),
           "weaker_endpoint_gt_1.0": subset_counts(T, 1.0)}

    # guards against the numbers already in the rebuttal (B4 strata, B9 verify)
    a, b = out["weaker_endpoint_gt_0.5"], out["weaker_endpoint_gt_1.0"]
    assert (a["n"], b["n"]) == (532, 100), (a["n"], b["n"])
    assert (a["guide_evaluable"], b["guide_evaluable"]) == (315, 55)
    assert (a["mm_supported"], b["mm_supported"]) == (462, 75)
    assert out["all_reversals"]["guide_evaluable"] == 3595
    for c in (a, b):
        assert c["mm_supported"] + c["mm_not_supported_no_fit"] \
            + c["mm_not_supported_fit_did_not_pass"] == c["n"]

    (REV / "high_magnitude_support.json").write_text(json.dumps(out, indent=1) + "\n")
    T.to_csv(REV / "high_magnitude_support_edges.csv.gz", index=False)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
