#!/usr/bin/env python3
"""B7 of the CSBJ revision (Reviewer 2 concern 5, Reviewer 3 minor 1): a valid test of the pure
power law against the exponentially truncated power law on the census degree tails.

The degree-distribution audit (scripts/analysis/degree_distribution_test.py) compared the truncated power
law only by AICc, because it contains the pure power law at lambda = 0, a boundary of the
parameter space, so the ordinary likelihood-ratio and Vuong tests do not apply. This script adds
the parametric-bootstrap likelihood-ratio test.

The fits are the ORIGINAL ones: choose_xmin, fit_alpha, loglik_powerlaw, fit_cutoff_powerlaw and
sample_powerlaw are imported from scripts/analysis/degree_distribution_test.py, and the point estimates are
first reproduced against data/census/degree_distribution_test.<family>.json.

Per family (regulator out-degree is the one the manuscript cites; target in-degree and reversals
per regulator for completeness):
  LR = 2 [ max over (alpha, lambda) of ll_cutoff  -  max over alpha of ll_powerlaw ]
  on the selected tail x >= xmin. The cutoff family contains the pure power law as lambda -> 0,
  so the supremum can never be below the power-law fit; a replicate in which the optimiser
  lands below it is recorded and its LR set to 0.
  Asymptotic reference only: 50:50 mixture of chi2_0 and chi2_1 (Self and Liang 1987).
  PRIMARY p, parametric bootstrap: n_tail draws from the fitted pure power law (same alpha and
  xmin); both models refitted with xmin held; p = (1 + #{LR_b >= LR_obs}) / (1 + valid B).
  SENSITIVITY, end to end: as in the original goodness-of-fit bootstrap, the tail size is
  Binomial(n, n_tail / n), the body is resampled from the observed values below xmin, xmin is
  re-chosen on each synthetic set, then both models are fitted on its tail.

Usage: python3 scripts/revision/truncated_powerlaw_lrt.py [--boot 2000] [--e2e 500] [--workers 10]
Writes data/revision/truncated_powerlaw_lrt.json
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import chi2

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))  # figstyle, imported by degree_distribution_test
_spec = importlib.util.spec_from_file_location("ddt", ROOT / "scripts/analysis/degree_distribution_test.py")
ddt = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(ddt)

CENSUS = ROOT / "data/census/census_master_edges.csv.gz"
OUT = ROOT / "data/revision/truncated_powerlaw_lrt.json"
SEED = 20261124
FAMILIES = ("regulator", "target", "reversal")


def degree_sequences() -> dict[str, np.ndarray]:
    """Exactly as run_single_analysis() in the original script."""
    e = pd.read_csv(CENSUS, usecols=["regulator", "target", "kind", "is_self"])
    e = e[~e.is_self]
    assert len(e) == 83_489 and int((e.kind == "rev").sum()) == 4_379
    return {"regulator": e.groupby("regulator").size().to_numpy(),
            "target": e.groupby("target").size().to_numpy(),
            "reversal": e[e.kind == "rev"].groupby("regulator").size().to_numpy()}


def lr_stat(tail: np.ndarray, xmin: int) -> tuple[float, float, float, float, bool]:
    """Return LR, alpha_pl, alpha_cut, lambda_cut, optimiser_below_boundary."""
    a = ddt.fit_alpha(tail, xmin)
    ll_pl = float(ddt.loglik_powerlaw(tail, a, xmin).sum())
    a_c, lam, ll_c = ddt.fit_cutoff_powerlaw(tail, xmin)
    raw = 2.0 * (float(ll_c.sum()) - ll_pl)
    return max(raw, 0.0), float(a), a_c, lam, raw < 0


def _replicate(task: tuple) -> dict:
    mode, seed, alpha, xmin, n, n_tail, below = task
    rng = np.random.default_rng(seed)
    try:
        if mode == "conditional":
            tail = ddt.sample_powerlaw(n_tail, alpha, xmin, rng).astype(float)
            xm = xmin
        else:
            n_t = rng.binomial(n, n_tail / n)
            syn = np.concatenate([ddt.sample_powerlaw(n_t, alpha, xmin, rng),
                                  rng.choice(below, size=n - n_t, replace=True)]).astype(int)
            xm, _, _, _ = ddt.choose_xmin(syn)
            if xm is None:
                return {"ok": False, "why": "no xmin with >= 50 tail points"}
            tail = syn[syn >= xm].astype(float)
        lr, _, _, _, below_b = lr_stat(tail, int(xm))
        return {"ok": True, "lr": lr, "below_boundary": below_b, "xmin": int(xm)}
    except RuntimeError as err:            # optimiser non-convergence, counted and reported
        return {"ok": False, "why": str(err)}


def bootstrap(mode: str, n_boot: int, seed_offset: int, alpha: float, xmin: int, data: np.ndarray,
              workers: int, label: str) -> list[dict]:
    seeds = np.random.SeedSequence([SEED, seed_offset]).spawn(n_boot)
    n, n_tail = len(data), int((data >= xmin).sum())
    below = data[data < xmin]
    tasks = [(mode, s, alpha, xmin, n, n_tail, below) for s in seeds]
    res, t0 = [], time.time()
    with ProcessPoolExecutor(max_workers=workers) as ex:
        for i, r in enumerate(ex.map(_replicate, tasks, chunksize=4), 1):
            res.append(r)
            if i % 100 == 0 or i == n_boot:
                print(f"  {label} {mode}: {i}/{n_boot} ({time.time() - t0:.0f}s)",
                      file=sys.stderr, flush=True)
    return res


def summarise(res: list[dict], lr_obs: float) -> dict:
    ok = [r for r in res if r["ok"]]
    fail = len(res) - len(ok)
    assert fail <= 0.01 * len(res), f"{fail} of {len(res)} replicates failed to fit"
    lrs = np.array([r["lr"] for r in ok])
    exceed = int((lrs >= lr_obs).sum())
    return {"replicates": len(res), "valid": len(ok), "failed": fail,
            "optimiser_below_boundary_set_to_0": int(sum(r["below_boundary"] for r in ok)),
            "exceedances": exceed, "p": (exceed + 1) / (len(ok) + 1),
            "null_lr_quantiles": {q: float(np.quantile(lrs, q)) for q in (0.5, 0.9, 0.95, 0.99)},
            "null_share_lr_zero": float((lrs < 1e-6).mean())}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--boot", type=int, default=2000)
    ap.add_argument("--e2e", type=int, default=500)
    ap.add_argument("--workers", type=int, default=10)
    ap.add_argument("--families", default=",".join(FAMILIES))
    args = ap.parse_args()

    seqs = degree_sequences()
    out = json.loads(OUT.read_text()) if OUT.exists() else {}
    out.update({"_what": "B7: parametric-bootstrap LRT, pure vs exponentially truncated power law",
                "seed": SEED, "fitter": "scripts/analysis/degree_distribution_test.py (imported, unchanged)"})
    for k, fam in enumerate(FAMILIES):
        if fam not in args.families.split(","):
            continue
        data = seqs[fam]
        stored = json.loads((ROOT / f"data/census/degree_distribution_test.{fam}.json").read_text())
        # 1. reproduce the published fit with the original functions
        xmin, alpha, ks, n_tail = ddt.choose_xmin(data)
        assert xmin == stored["xmin"] and n_tail == stored["n_tail"], (fam, xmin, n_tail)
        assert abs(alpha - stored["alpha"]) < 1e-9 and abs(ks - stored["ks_distance"]) < 1e-12, fam
        tail = data[data >= xmin].astype(float)
        lr_obs, a_pl, a_c, lam, below_obs = lr_stat(tail, xmin)
        ll_st = stored["model_comparison"]["log_likelihood"]
        assert abs(a_pl - stored["alpha"]) < 1e-9, fam
        lr_stored = 2.0 * (ll_st["cutoff_power_law"] - ll_st["power_law"])
        assert abs(lr_obs - lr_stored) < 1e-6, (fam, lr_obs, lr_stored)
        print(f"{fam}: reproduced xmin {xmin}, alpha {alpha:.4f}, n_tail {n_tail}, "
              f"LR {lr_obs:.3f}", flush=True)
        # 2. bootstraps
        cond = summarise(bootstrap("conditional", args.boot, 10 * k + 1, alpha, xmin, data,
                                   args.workers, fam), lr_obs)
        e2e = summarise(bootstrap("end_to_end", args.e2e, 10 * k + 2, alpha, xmin, data,
                                  args.workers, fam), lr_obs) if args.e2e else None
        out[fam] = {
            "label": stored["label"], "n": int(len(data)), "xmin": xmin, "n_tail": n_tail,
            "alpha_power_law": alpha, "cutoff_alpha": a_c, "cutoff_lambda": lam,
            "cutoff_alpha_at_lower_bound": bool(a_c < 1e-5),
            "lr_observed": lr_obs, "delta_aicc_power_law_minus_cutoff":
                stored["model_comparison"]["aicc"]["power_law"]
                - stored["model_comparison"]["aicc"]["cutoff_power_law"],
            "gof_p_published": stored.get("gof_p"),
            "p_asymptotic_chibar2": float(0.5 * chi2.sf(lr_obs, 1)) if lr_obs > 0 else 1.0,
            "p_bootstrap_conditional_xmin": cond,
            "p_bootstrap_end_to_end": e2e,
        }
        OUT.write_text(json.dumps(out, indent=1))      # checkpoint after each family
        print(f"{fam}: p_boot {cond['p']:.4f}  p_e2e {e2e['p'] if e2e else None}  "
              f"p_chibar2 {out[fam]['p_asymptotic_chibar2']:.4f}", flush=True)


if __name__ == "__main__":
    main()
