#!/usr/bin/env python3
"""R2.1 point 5: are the deposited log2 fold changes shrunk?

Documentation (Zhu et al. bioRxiv 2025.12.23.696273, Methods "differential expression"): pseudobulk
DESeq2 in its python implementation (PyDESeq2), negative-binomial GLM with cell number, donor and
perturbation terms, Wald test against non-targeting pseudobulks; no shrinkage step is described.
The dataset card defines zscore = logFC / lfcSE.

Empirical test, independent of the text. In PyDESeq2 the Wald p-value is computed from the
maximum-likelihood coefficient and its standard error; lfc_shrink() later overwrites the
log-fold-change and SE columns but leaves the p-values from the unshrunk test. So if the deposited
log_fc and lfcSE reproduce the deposited p_value exactly through p = 2 * Phi(-|log_fc / lfcSE|),
the deposited log_fc is the unshrunk estimate. After apeGLM-type shrinkage they would not.
Then confirm that the census effect sizes are these same deposited values.

Input: ../data/GWCD4i.DE_stats.h5ad (released atlas DE statistics, layers log_fc, lfcSE, zscore,
p_value, baseMean), data/census/census_master_edges.csv.gz.
Output: data/revision/deposited_lfc_shrinkage_check.json
"""
from __future__ import annotations

import json
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[2]
H5 = ROOT.parent / "data/GWCD4i.DE_stats.h5ad"
N_ROWS = 1500
SEED = 20261124


def decode(values) -> np.ndarray:
    return np.array([v.decode() if isinstance(v, bytes) else str(v) for v in values])


def categorical(f: h5py.File, key: str) -> np.ndarray:
    node = f[key]
    if isinstance(node, h5py.Group):
        cats = decode(node["categories"][:])
        return cats[node["codes"][:]]
    return decode(node[:])


def main() -> None:
    out: dict = {"_what": "R2.1 point 5: shrinkage status of the deposited log2 fold changes"}
    with h5py.File(H5, "r") as f:
        n_obs, n_var = f["layers/log_fc"].shape
        assert (n_obs, n_var) == (33983, 10282), (n_obs, n_var)
        rows = np.sort(np.random.default_rng(SEED).choice(n_obs, N_ROWS, replace=False))
        L = {k: f[f"layers/{k}"][rows, :] for k in ("log_fc", "lfcSE", "zscore", "p_value", "baseMean")}
        cond = categorical(f, "obs/culture_condition")
        contrast = categorical(f, "obs/target_contrast")
        genes = decode(f["var/gene_ids"][:])
    ok = np.isfinite(L["log_fc"]) & np.isfinite(L["lfcSE"]) & (L["lfcSE"] > 0) & np.isfinite(L["p_value"])
    z = L["log_fc"][ok] / L["lfcSE"][ok]
    p_rebuilt = 2 * stats.norm.sf(np.abs(z))
    p_dep = L["p_value"][ok]
    zs = L["zscore"][ok]
    big = p_dep > 1e-300                                   # relative error undefined at underflow
    rel = np.abs(p_rebuilt[big] - p_dep[big]) / p_dep[big]
    out["wald_identity"] = {
        "rows_sampled": int(N_ROWS), "cells_tested": int(ok.sum()),
        "zscore_equals_logfc_over_se_max_abs_diff": float(np.nanmax(np.abs(zs - z))),
        "p_rebuilt_vs_deposited_median_rel_diff": float(np.median(rel)),
        "p_rebuilt_vs_deposited_q999_rel_diff": float(np.quantile(rel, 0.999)),
        "p_rebuilt_vs_deposited_max_rel_diff": float(rel.max()),
        "share_rel_diff_below_1e-6": float((rel < 1e-6).mean()),
    }
    # low-count behaviour: unshrunk estimates fan out at low baseMean; shrunk ones are pulled in
    bm = L["baseMean"][ok]
    lf = np.abs(L["log_fc"][ok])
    q = np.quantile(bm, [0.1, 0.9])
    out["low_count_fan"] = {
        "median_abs_lfc_lowest_decile_baseMean": float(np.median(lf[bm <= q[0]])),
        "median_abs_lfc_highest_decile_baseMean": float(np.median(lf[bm >= q[1]])),
        "median_se_lowest_decile_baseMean": float(np.median(L["lfcSE"][ok][bm <= q[0]])),
        "median_se_highest_decile_baseMean": float(np.median(L["lfcSE"][ok][bm >= q[1]])),
    }

    # the census effects are the deposited values: match census edges to deposited rows
    E = pd.read_csv(ROOT / "data/census/census_master_edges.csv.gz",
                    usecols=["regulator_ensg", "target_ensg", "is_self", "lfc_Rest", "se_Rest",
                             "lfc_Stim48", "se_Stim48"])
    E = E[~E.is_self.astype(bool)].sample(300, random_state=SEED)
    col = {g: i for i, g in enumerate(genes)}
    lab = pd.Series(np.arange(n_obs), index=pd.MultiIndex.from_arrays([contrast, cond]))
    lab = lab[~lab.index.duplicated(keep=False)]
    diffs = []
    with h5py.File(H5, "r") as f:
        for e in E.itertuples(index=False):
            for st, lc, sc in (("Rest", "lfc_Rest", "se_Rest"), ("Stim48hr", "lfc_Stim48", "se_Stim48")):
                key = (e.regulator_ensg, st)
                if key not in lab.index or e.target_ensg not in col:
                    continue
                r, c = int(lab[key]), col[e.target_ensg]
                diffs.append((abs(f["layers/log_fc"][r, c] - getattr(e, lc)),
                              abs(f["layers/lfcSE"][r, c] - getattr(e, sc))))
    d = np.array(diffs)
    assert len(d) >= 400, f"only {len(d)} census endpoints matched to deposited rows"
    out["census_matches_deposited"] = {
        "endpoints_matched": int(len(d)),
        "max_abs_diff_lfc": float(d[:, 0].max()), "max_abs_diff_se": float(d[:, 1].max()),
    }
    dst = ROOT / "data/revision/deposited_lfc_shrinkage_check.json"
    dst.write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
