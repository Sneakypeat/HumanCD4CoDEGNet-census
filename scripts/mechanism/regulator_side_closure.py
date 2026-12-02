#!/usr/bin/env python3
"""Step 1 of the mechanism plan: regulator-side closure, exactly as pre-specified in
PRESPEC_mechanism_step1_regulator_side.md (refuses to run if that file changed).

Do regulators whose knockdown depth (E1) or own expression (E2) changes between Rest and
Stim48hr carry more reversals?
  outcome  reversal fraction = reversals / non-self census edges, regulators with >= 10 edges
  E1       own-gene log2FC in the regulator's own knockdown row (layer log_fc), Stim48hr - Rest
  E2       log2(target_baseMean + 1), Stim48hr - Rest
  primary  Spearman rho(reversal fraction, |E|), two-sided permutation p (20,000), Holm over E1
           and E2, bootstrap 95% interval (2,000 regulator resamples)
  decision an exposure reopens the regulator side only if Holm p < 0.05 and rho >= +0.10

Writes data/mechanism/regulator_side_closure.json and _regulators.tsv
"""
from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy.stats import rankdata, spearmanr

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT / "scripts"), str(ROOT / "scripts/analysis")]
from arce_protein_rna_concordance import ZHU, categorical  # noqa: E402

PRESPEC = ROOT / "docs/prereg/PRESPEC_mechanism_step1_regulator_side.md"
SEAL = ROOT / "docs/prereg/PRESPEC_mechanism_step1_regulator_side.sha256"
CENSUS = ROOT / "data/census/census_master_edges.csv.gz"
KD_TABLE = ROOT / "data/response_shape/source/guide_kd_efficiency.suppl_table.csv"
OUT = ROOT / "data/mechanism/regulator_side_closure.json"
OUT_TSV = ROOT / "data/mechanism/regulator_side_closure_regulators.tsv"
SEED, N_PERM, N_BOOT, MIN_EDGES = 20261023, 20000, 2000, 10
STATES = ("Rest", "Stim48hr")


def check_seal() -> str:
    got = hashlib.sha256(PRESPEC.read_bytes()).hexdigest()
    want = SEAL.read_text().split()[0]
    if got != want:
        raise SystemExit(f"pre-specification changed after sealing: {got} != {want}")
    return got


def perm_spearman(y: np.ndarray, x: np.ndarray, rng: np.random.Generator) -> tuple[float, float]:
    ry, rx = rankdata(y), rankdata(x)
    ry = (ry - ry.mean()) / ry.std(); rx = (rx - rx.mean()) / rx.std()
    rho = float(np.mean(ry * rx))
    null = np.array([np.mean(ry * rng.permutation(rx)) for _ in range(N_PERM)])
    return rho, float((1 + np.sum(np.abs(null) >= abs(rho))) / (N_PERM + 1))


def boot_ci(y: np.ndarray, x: np.ndarray, rng: np.random.Generator) -> list[float]:
    n = len(y)
    vals = []
    for _ in range(N_BOOT):
        i = rng.integers(0, n, n)
        vals.append(spearmanr(y[i], x[i]).statistic)
    return [float(np.nanquantile(vals, 0.025)), float(np.nanquantile(vals, 0.975))]


def partial_spearman(y: np.ndarray, x: np.ndarray, c: np.ndarray) -> float:
    ry, rx, rc = (rankdata(v) for v in (y, x, c))
    res = lambda a: a - np.polyval(np.polyfit(rc, a, 1), rc)   # noqa: E731
    return float(np.corrcoef(res(ry), res(rx))[0, 1])


def holm(p: list[float]) -> list[float]:
    order = np.argsort(p); m = len(p); adj = np.empty(m); run = 0.0
    for rank, i in enumerate(order):
        run = max(run, min(1.0, (m - rank) * p[i])); adj[i] = run
    return adj.tolist()


def main() -> None:
    seal = check_seal()
    rng = np.random.default_rng(SEED)
    e = pd.read_csv(CENSUS, usecols=["regulator", "regulator_ensg", "is_self", "kind"])
    e = e[~e["is_self"]]
    reg = (e.groupby(["regulator", "regulator_ensg"])
             .agg(n_edges=("kind", "size"), n_rev=("kind", lambda k: int((k == "rev").sum())))
             .reset_index())
    assert reg["regulator"].is_unique and len(reg) == 617, len(reg)
    reg = reg[reg["n_edges"] >= MIN_EDGES].reset_index(drop=True)
    reg["rev_frac"] = reg["n_rev"] / reg["n_edges"]

    with h5py.File(ZHU, "r") as f:
        var = categorical(f["var"], "gene_ids")
        tc = categorical(f["obs"], "target_contrast").astype(str)
        cond = categorical(f["obs"], "culture_condition").astype(str)
        base = f["obs/target_baseMean"][:]
        row = {(t, c): i for i, (t, c) in enumerate(zip(tc, cond))}
        col = {g: j for j, g in enumerate(var)}
        need = sorted({row[(g, s)] for g in reg["regulator_ensg"] for s in STATES})
        lfc_rows = f["layers/log_fc"][need, :]
    at = {r: k for k, r in enumerate(need)}
    for s in STATES:
        idx = [row[(g, s)] for g in reg["regulator_ensg"]]
        reg[f"self_lfc_{s}"] = [lfc_rows[at[i], col[g]] if g in col else np.nan
                                for i, g in zip(idx, reg["regulator_ensg"])]
        reg[f"target_baseMean_{s}"] = base[idx]
    reg["E1"] = reg["self_lfc_Stim48hr"] - reg["self_lfc_Rest"]
    reg["E2"] = np.log2(reg["target_baseMean_Stim48hr"] + 1) - np.log2(reg["target_baseMean_Rest"] + 1)

    # guide-level knockdown fraction, secondary only
    kd = pd.read_csv(KD_TABLE)
    kd = kd[kd["culture_condition"].isin(STATES) & (kd["ntc_mean_expr"] > 0)]
    kd["kd_frac"] = 1 - kd["guide_mean_expr"] / kd["ntc_mean_expr"]
    frac = kd.groupby(["perturbed_gene_id", "culture_condition"])["kd_frac"].mean().unstack()
    reg["E1_guide_kd_frac_change"] = (frac["Stim48hr"] - frac["Rest"]).reindex(reg["regulator_ensg"]).to_numpy()

    primary, p_raw = {}, []
    for name in ("E1", "E2"):
        d = reg.dropna(subset=[name])
        y, x = d["rev_frac"].to_numpy(), d[name].abs().to_numpy()
        rho, p = perm_spearman(y, x, rng)
        primary[name] = {"n_regulators": int(len(d)), "dropped_missing": int(len(reg) - len(d)),
                         "rho_abs": rho, "perm_p": p, "ci95": boot_ci(y, x, rng)}
        p_raw.append(p)
    for name, padj in zip(("E1", "E2"), holm(p_raw)):
        primary[name]["holm_p"] = padj
        primary[name]["reopens_regulator_side"] = bool(padj < 0.05 and primary[name]["rho_abs"] >= 0.10)

    secondary = {}
    for name in ("E1", "E2", "E1_guide_kd_frac_change"):
        d = reg.dropna(subset=[name])
        secondary[name] = {
            "n": int(len(d)),
            "rho_signed": float(spearmanr(d["rev_frac"], d[name]).statistic),
            "rho_abs": float(spearmanr(d["rev_frac"], d[name].abs()).statistic),
            "partial_rho_abs_given_log_edges": partial_spearman(
                d["rev_frac"].to_numpy(), d[name].abs().to_numpy(), np.log(d["n_edges"].to_numpy()))}
    d = reg.dropna(subset=["E1", "E2"])
    X = pd.DataFrame({"abs_E1_z": (d["E1"].abs() - d["E1"].abs().mean()) / d["E1"].abs().std(),
                      "abs_E2_z": (d["E2"].abs() - d["E2"].abs().mean()) / d["E2"].abs().std(),
                      "log_edges": np.log(d["n_edges"])})
    model = sm.GLM(np.column_stack([d["n_rev"], d["n_edges"] - d["n_rev"]]), sm.add_constant(X),
                   family=sm.families.Binomial())
    # quasi-binomial: dispersion from the ML fit's Pearson chi2 / df. fit(scale="X2") is not used:
    # with a two-column binomial endog it reported 0.164 where Pearson chi2 / df is 10.66.
    disp = float(model.fit().pearson_chi2 / model.fit().df_resid)
    glm = model.fit(scale=disp)
    assert abs(glm.scale - disp) < 1e-9 and disp > 1, disp
    secondary["quasibinomial_glm"] = {
        "n": int(len(d)), "dispersion": float(glm.scale),
        "odds_ratio_per_sd": {k: float(np.exp(glm.params[k])) for k in ("abs_E1_z", "abs_E2_z")},
        "p": {k: float(glm.pvalues[k]) for k in ("abs_E1_z", "abs_E2_z")}}

    reopened = [k for k, v in primary.items() if v["reopens_regulator_side"]]
    out = {"_what": "mechanism plan step 1: regulator-side closure (pre-specified)",
           "prespec": PRESPEC.name, "prespec_sha256": seal, "seed": SEED, "n_perm": N_PERM,
           "n_boot": N_BOOT, "min_edges": MIN_EDGES, "n_regulators": int(len(reg)),
           "n_regulators_with_reversal": int((reg["n_rev"] > 0).sum()),
           "primary": primary, "secondary_descriptive": secondary,
           "decision": ("regulator side REOPENED for " + ", ".join(reopened)) if reopened
                       else "regulator side CLOSED for E1 and E2"}
    OUT.write_text(json.dumps(out, indent=1, default=float))
    reg.to_csv(OUT_TSV, sep="\t", index=False)
    print(json.dumps({k: out[k] for k in ("n_regulators", "n_regulators_with_reversal", "primary",
                                          "decision")}, indent=1, default=float))
    print(json.dumps(secondary, indent=1, default=float))


if __name__ == "__main__":
    main()
