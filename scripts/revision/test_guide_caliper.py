#!/usr/bin/env python3
"""Regression test for A04: guide_level_holdout.py must match on 0.25 SD, not 0.25 log units.

The A4 matcher (arce_matched_recurrence.match2d) applies its 0.25 caliper per axis and expects
axes standardised over the matching population. Before the A04 fix the guide script passed raw
natural-log magnitude and SE, so the caliper meant 0.25 log units. This drives the real
part1_census and part2_independent on small synthetic inputs whose geometry makes the two
scales disagree, in both directions:

  part 1  log-magnitude spread is WIDE (SD about 2.3), so 0.25 SD is about 0.58 log units. A
          stable edge 0.40 log units from a reversal is inside 0.25 SD but outside 0.25 log
          units: the fixed call matches it, the old call does not.
  part 2  log-magnitude spread is NARROW (SD about 0.30), so 0.25 SD is about 0.075 log units.
          A stable edge 0.20 log units away is inside 0.25 log units but outside 0.25 SD: the
          old call matches it, the fixed call does not.

Each input also carries one reversal with an identical stable edge in a second regulator, which
matches on either scale, so no matched set is empty.

Run:  python3 scripts/revision/test_guide_caliper.py [path/to/guide_level_holdout.py]
With no argument it tests the repository script. Pointing it at the pre-A04 script must fail.
"""
from __future__ import annotations

import importlib.util
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path[:0] = [str(ROOT / "scripts"), str(ROOT / "scripts/analysis")]
sys.path.insert(0, str(HERE))
SRC = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else HERE / "guide_level_holdout.py"

spec = importlib.util.spec_from_file_location("guide_level_holdout_under_test", SRC)
gl = importlib.util.module_from_spec(spec)
spec.loader.exec_module(gl)
gl.N_BOOT = 20                       # intervals are not under test; keep the run fast

M0, SE0 = 0.1, 0.05


def _sd(x) -> float:
    return float(np.std(np.log(np.asarray(x, float)), ddof=0))


# ---------------------------------------------------------------- part 1 input
def census_input() -> pd.DataFrame:
    """Regulator R1: a reversal, a stable edge 0.40 log units away on magnitude (same SE), and two
    far stable edges that widen the spread. Regulator R2: a reversal and an identical stable."""
    rows = [  # regulator, kind, minmag, se_weak
        ("R1", "rev", M0, SE0),
        ("R1", "stable", M0 * np.exp(0.40), SE0),
        ("R1", "stable", M0 * np.exp(4.0), SE0 * np.exp(3.0)),
        ("R1", "stable", M0 * np.exp(-4.0), SE0 * np.exp(-3.0)),
        ("R2", "rev", 0.2, SE0),
        ("R2", "stable", 0.2, SE0),
    ]
    E = pd.DataFrame(rows, columns=["regulator", "kind", "minmag", "se_weak"])
    rev = E.kind == "rev"
    E["lfc_Rest"] = np.where(rev, -E.minmag, E.minmag)            # Rest is the weaker endpoint
    E["lfc_Stim48"] = 5.0
    for i, g in enumerate(gl.GUIDES):                             # per-guide signs: all reproduce
        E[f"{g}_lfc_Rest"] = E.lfc_Rest * (1 + 0.1 * i) + np.arange(len(E)) * 1e-3
        E[f"{g}_lfc_Stim48hr"] = E.lfc_Stim48 + np.arange(len(E)) * 1e-2 * (i + 1)
        E[f"{g}_repro"] = True
    E["log_minmag"], E["log_se_weak"] = np.log(E.minmag), np.log(E.se_weak)
    E["both_avail"] = True
    E["repro_both"] = True
    E["repro_mean"] = 1.0
    return E


# ---------------------------------------------------------------- part 2 input
def guide_input() -> dict:
    """Two regulators fitted in both guides. RA: a reversal, a stable 0.20 log units away (same SE)
    and two stables at +/-0.5 that set a NARROW spread. RB: a reversal and an identical stable.
    Every regulator's own targets pass all three discovery thresholds; other genes never do."""
    targets = {  # target: (regulator, kind, Rest magnitude, Rest SE)
        "t_rev1": ("RA", "rev", M0, SE0),
        "t_cand": ("RA", "stable", M0 * np.exp(0.20), SE0),
        "t_lo": ("RA", "stable", M0 * np.exp(-0.5), SE0 * np.exp(1.0)),
        "t_hi": ("RA", "stable", M0 * np.exp(0.5), SE0 * np.exp(-1.0)),
        "t_rev2": ("RB", "rev", M0, SE0),
        "t_stab2": ("RB", "stable", M0, SE0),
    }
    regs = ["RA", "RB"]
    var = pd.Index(regs + list(targets))
    n_rows = 2 * len(regs)                                        # one Rest and one Stim row each
    rows = {r: {"Rest": 2 * k, "Stim48hr": 2 * k + 1} for k, r in enumerate(regs)}
    lfc = np.zeros((n_rows, len(var)), np.float32)
    se = np.full((n_rows, len(var)), SE0, np.float32)
    p = np.ones((n_rows, len(var)), np.float32)
    for t, (r, kind, m, s) in targets.items():
        j = var.get_loc(t)
        rR, rS = rows[r]["Rest"], rows[r]["Stim48hr"]
        lfc[rR, j] = -m if kind == "rev" else m
        lfc[rS, j] = 5.0
        se[rR, j], se[rS, j] = s, SE0
        p[rR, j] = p[rS, j] = 1e-6
    G = {}
    for g in gl.GUIDES:
        G[g] = {"var": var, "rows": rows, "log_fc": lfc.copy(), "lfcSE": se.copy(),
                "p_value": p.copy(), "adj_p_value": p.copy()}
    return G


# ---------------------------------------------------------------- geometry the test relies on
def test_inputs_separate_the_two_scales() -> None:
    E = census_input()
    sd1 = _sd(E.minmag)
    assert 0.25 * sd1 > 0.40 > 0.25, sd1               # inside 0.25 SD, outside 0.25 log units
    mags = [M0, M0 * np.exp(0.2), M0 * np.exp(-0.5), M0 * np.exp(0.5), M0, M0]
    sd2 = _sd(mags)
    assert 0.25 * sd2 < 0.20 <= 0.25, sd2               # outside 0.25 SD, inside 0.25 log units


# ---------------------------------------------------------------- the regression checks
def test_part1_matches_on_sd_caliper() -> None:
    with tempfile.TemporaryDirectory() as tmp:
        gl.OUT_EDGES = gl.LEGACY_OUT_EDGES = Path(tmp) / "edges.csv.gz"
        res = gl.part1_census(census_input())
    n = res["strata"][">0.0"]["n_matched_pairs"]
    assert n == 2, f"part 1: expected 2 pairs under a 0.25 SD caliper, got {n} (log-unit caliper gives 1)"


def test_part2_matches_on_sd_caliper() -> None:
    res = gl.part2_independent(guide_input())
    for thr, r in res.items():
        n = r["matched"]["n_pairs"]
        assert n == 2, f"part 2 {thr}: expected 2 pairs under a 0.25 SD caliper, got {n} (log-unit caliper gives 4)"


def test_legacy_flag_keeps_the_log_unit_caliper() -> None:
    with tempfile.TemporaryDirectory() as tmp:
        res1 = gl.part1_census(census_input(), legacy=True, out_edges=Path(tmp) / "e.csv.gz")
    assert res1["strata"][">0.0"]["n_matched_pairs"] == 1, res1["strata"][">0.0"]["n_matched_pairs"]
    res2 = gl.part2_independent(guide_input(), legacy=True)
    assert all(r["matched"]["n_pairs"] == 4 for r in res2.values()), \
        {k: r["matched"]["n_pairs"] for k, r in res2.items()}
    assert "standardisation" not in res1 and all("standardisation" not in r for r in res2.values())


def test_edge_table_carries_no_z_columns() -> None:
    with tempfile.TemporaryDirectory() as tmp:
        out = Path(tmp) / "edges.csv.gz"
        gl.part1_census(census_input(), out_edges=out)
        cols = set(pd.read_csv(out, nrows=1).columns)
    assert not cols & {"z_log_minmag", "z_log_se_weak", "bg"}, cols


def main() -> None:
    tests = [test_inputs_separate_the_two_scales, test_part1_matches_on_sd_caliper,
             test_part2_matches_on_sd_caliper, test_legacy_flag_keeps_the_log_unit_caliper,
             test_edge_table_carries_no_z_columns]
    print(f"module under test: {SRC}")
    failed = 0
    for t in tests:
        try:
            t()
            print(f"PASS {t.__name__}")
        except Exception as exc:                   # report every failure, then exit non-zero
            failed += 1
            print(f"FAIL {t.__name__}: {type(exc).__name__}: {exc}")
    print(f"{len(tests) - failed}/{len(tests)} passed")
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
