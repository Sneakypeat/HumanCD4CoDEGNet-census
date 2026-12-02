#!/usr/bin/env python3
"""A1: how many sign reversals does noise alone produce? (CSBJ revision, Reviewer 2 concern 1)

The reviewer's argument is that an edge enters the census by passing significance in each state
separately, that some of those calls are false, and that a false call carries a random sign, so a
few per cent of opposite-sign edges could be manufactured by noise alone.

The direct test is an empirical null built from the atlas's own non-targeting controls. Each
donor-and-state shard contains ~951 non-targeting guides. We pair them into sham "perturbations"
matched to the real design (the real library gives a median of two guides per targeted gene), and
contrast each sham against the remaining non-targeting pool. A sham perturbation has no effect by
construction, so every edge it produces is noise, generated with the real cell numbers, the real
sequencing depth and the real donor structure.

The comparison must be estimator-matched. The published census comes from the atlas authors'
differential-expression pipeline, so a null computed with a different estimator would not be
comparable to it. This script therefore puts BOTH the sham perturbations AND the real perturbations
through one estimator built from the sufficient statistics, and reports:

  * the sham reversal rate (noise only),
  * the real reversal rate under the same estimator,
  * the published reversal rate, as an external check that the estimator tracks it.

Estimator, per guide-group (sham or real) and per target gene:
    per donor d and state c:  mean_{d,c} = sum(scaled) / n_cells, for the group and for its control
                              effect_{d,c} = log2((mean_group + EPS) / (mean_control + EPS))
    across the four donors:   effect_c = mean_d(effect_{d,c}),  se_c = sd_d(effect_{d,c}) / sqrt(4)
                              z_c = effect_c / se_c
An edge is eligible when |z_Rest| >= Z_THR and |z_Stim48| >= Z_THR, and it reverses when the two
effects have opposite signs. Z_THR is the empirical adjusted-p < 0.10 boundary in z recorded by
scripts/se_noise_floor.py, so the eligibility gate matches the published census.

Controls are leave-the-group-out non-targeting pools in both arms, so the sham and real analyses are
treated identically and neither can borrow its control from the other.

Writes data/revision/ntc_sham_null.json
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

K_SUBSTATE = 3
EPS = 1e-9
SEED = 20261123
GUIDES_PER_SHAM = 2
Z_GRID = (2.0, 2.576, 3.291)          # padj ~0.10, ~0.01, ~0.001 two-sided boundaries
Z_PUBLISHED = 2.016420289755535       # Rest boundary from se_noise_floor.py; the gate used below
DONORS = ("D1", "D2", "D3", "D4")
STATES = ("Rest", "Stim48hr")


def load_shard(work: Path, donor: str, state: str):
    """Per-guide total scaled sum and cell count, summed over the three activation sub-states.

    allow_pickle is required because the archives store string arrays (guide and gene identifiers).
    These .npz files were written by our own pipeline on our own cluster and are not third-party
    input, so arbitrary-code-execution risk from unpickling does not apply here.
    """
    z = np.load(work / f"{donor}_{state}.sufstat.npz", allow_pickle=True)
    assert str(z["donor"][0]) == donor and str(z["condition"][0]) == state
    scaled = z["scaled_sum"]                       # (guides, K, genes)
    counts = z["counts_by_state"]                  # (guides, K)
    assert scaled.shape[1] == K_SUBSTATE and counts.shape == scaled.shape[:2]
    return (scaled.sum(axis=1),                    # (guides, genes)
            counts.sum(axis=1).astype(np.int64),   # (guides,)
            z["guides"].astype(str), z["guide_gene"].astype(str),
            z["is_ntc_guide"].astype(bool), z["target_genes"].astype(str))


# Guide membership differs between shards: a guide appears only where it was detected in that
# donor and state, so the eight shards carry 21,176 to 24,796 guides and 827 to 980 non-targeting
# guides. Rows are therefore addressed by guide NAME, never by position, and every group is
# restricted to guides present in all eight shards so that each contributes all four donors.
# Target genes are identically ordered in all shards, which is asserted rather than assumed.


def group_effect(sums: np.ndarray, cells: np.ndarray, rows: np.ndarray,
                 pool_sum: np.ndarray, pool_cells: int, drop_from_pool: bool) -> np.ndarray:
    """log2 ratio of a guide group's mean to the non-targeting pool's mean.

    The pool total is precomputed once per shard; when the group is itself made of non-targeting
    guides its own contribution is subtracted, so a sham is never compared against itself.
    """
    g_sum = sums[rows].sum(axis=0)
    g_cells = int(cells[rows].sum())
    c_sum = pool_sum - g_sum if drop_from_pool else pool_sum
    c_cells = pool_cells - g_cells if drop_from_pool else pool_cells
    if g_cells == 0 or c_cells <= 0:
        return np.full(sums.shape[1], np.nan)
    return np.log2((g_sum / g_cells + EPS) / (c_sum / c_cells + EPS))


def combine(per_donor: list[np.ndarray]) -> tuple[np.ndarray, np.ndarray]:
    """Across-donor mean effect and its standard error."""
    M = np.vstack(per_donor)                       # (donors, genes)
    n = np.isfinite(M).sum(axis=0)
    with np.errstate(invalid="ignore"):
        eff = np.nanmean(M, axis=0)
        sd = np.nanstd(M, axis=0, ddof=1)
        se = sd / np.sqrt(np.maximum(n, 1))
    bad = (n < len(per_donor)) | ~np.isfinite(se) | (se <= 0)
    eff[bad] = np.nan
    se[bad] = np.nan
    return eff, se


def reversal_stats(eff: dict, se: dict, z_thr: float) -> dict:
    """Eligibility and sign-reversal counts for one z threshold, over all groups x genes."""
    zr = eff["Rest"] / se["Rest"]
    zs = eff["Stim48hr"] / se["Stim48hr"]
    ok = np.isfinite(zr) & np.isfinite(zs)
    elig = ok & (np.abs(zr) >= z_thr) & (np.abs(zs) >= z_thr)
    rev = elig & (np.sign(eff["Rest"]) != np.sign(eff["Stim48hr"]))
    return {"tested": int(ok.sum()), "both_significant": int(elig.sum()),
            "reversing": int(rev.sum()),
            "reversal_rate": float(rev.sum() / elig.sum()) if elig.sum() else float("nan"),
            "eligible_fraction_of_tested": float(elig.sum() / ok.sum()) if ok.sum() else float("nan")}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--work", required=True, help="dir holding D*_{Rest,Stim48hr}.sufstat.npz")
    ap.add_argument("--out", required=True)
    ap.add_argument("--max-real", type=int, default=0, help="limit real genes, for a smoke test")
    a = ap.parse_args()
    rng = np.random.default_rng(SEED)

    shard, index, targets, gmeta = {}, {}, None, {}
    for d in DONORS:
        for s in STATES:
            sums, cells, guides, guide_gene, is_ntc, tg = load_shard(Path(a.work), d, s)
            if targets is None:
                targets = tg
            else:                                   # gene axis must be identical across shards
                assert np.array_equal(targets, tg), f"target gene order differs in {d}_{s}"
            assert len(set(guides)) == len(guides), f"duplicate guide names in {d}_{s}"
            shard[(d, s)] = (sums, cells)
            index[(d, s)] = {g: i for i, g in enumerate(guides)}
            for g, gg, nt in zip(guides, guide_gene, is_ntc):
                prev = gmeta.get(g)
                if prev is None:
                    gmeta[g] = (gg, bool(nt))
                else:                               # a guide's identity must not change by shard
                    assert prev == (gg, bool(nt)), f"guide {g} inconsistent across shards"
            print(f"[load] {d} {s}: {cells.sum():,} cells, {len(guides):,} guides "
                  f"({int(is_ntc.sum())} NTC)", flush=True)
    n_genes = len(targets)

    # guides usable everywhere: present in all eight shards
    common = sorted(set.intersection(*(set(ix) for ix in index.values())))
    assert common, "no guide is present in all shards"
    ntc_names = [g for g in common if gmeta[g][1]]
    print(f"[guides] {len(common):,} present in all 8 shards; {len(ntc_names)} non-targeting",
          flush=True)

    def rows_for(names: list[str], d: str, s: str) -> np.ndarray:
        return np.array([index[(d, s)][n] for n in names], dtype=np.int64)

    # non-targeting pool totals, once per shard: makes every contrast O(group size), not O(pool)
    pool = {}
    for k, (sums, cells) in shard.items():
        r = rows_for(ntc_names, *k)
        pool[k] = (sums[r].sum(axis=0), int(cells[r].sum()))

    # ---- sham perturbations: disjoint pairs of non-targeting guides ----
    order = list(rng.permutation(np.array(ntc_names)))
    n_sham = len(order) // GUIDES_PER_SHAM
    shams = [[str(x) for x in order[i * GUIDES_PER_SHAM:(i + 1) * GUIDES_PER_SHAM]]
             for i in range(n_sham)]
    assert len({x for g in shams for x in g}) == n_sham * GUIDES_PER_SHAM, "sham guides reused"

    sham_eff = {s: [] for s in STATES}
    for si, names in enumerate(shams):
        for s in STATES:
            per_donor = [group_effect(*shard[(d, s)], rows_for(names, d, s), *pool[(d, s)], True)
                         for d in DONORS]
            sham_eff[s].append(combine(per_donor))
        if (si + 1) % 100 == 0:
            print(f"[sham] {si + 1}/{n_sham}", flush=True)
    sham = {s: {"eff": np.concatenate([e for e, _ in sham_eff[s]]),
                "se": np.concatenate([v for _, v in sham_eff[s]])} for s in STATES}

    # ---- real perturbations: the targeted genes, same estimator, same control pools ----
    by_gene: dict[str, list[str]] = {}
    for g in common:
        gg, nt = gmeta[g]
        if not nt and gg != "NTC":
            by_gene.setdefault(gg, []).append(g)
    real_genes = sorted(by_gene)
    if a.max_real:
        real_genes = sorted(rng.choice(real_genes, min(a.max_real, len(real_genes)), replace=False))
    real_eff = {s: [] for s in STATES}
    for gi, gene in enumerate(real_genes):
        names = by_gene[gene]
        for s in STATES:
            per_donor = [group_effect(*shard[(d, s)], rows_for(names, d, s), *pool[(d, s)], False)
                         for d in DONORS]
            real_eff[s].append(combine(per_donor))
        if (gi + 1) % 500 == 0:
            print(f"[real] {gi + 1}/{len(real_genes)}", flush=True)
    real = {s: {"eff": np.concatenate([e for e, _ in real_eff[s]]),
                "se": np.concatenate([v for _, v in real_eff[s]])} for s in STATES}

    out = {
        "_what": "empirical reversal rate under a non-targeting sham null, estimator-matched to real perturbations",
        "seed": SEED, "guides_per_sham": GUIDES_PER_SHAM, "n_sham_groups": n_sham,
        "n_ntc_guides_common": len(ntc_names), "n_guides_common": len(common),
        "n_real_genes": len(real_genes), "n_target_genes": n_genes,
        "guides_per_real_gene_median": float(np.median([len(by_gene[g]) for g in real_genes])),
        "donors": list(DONORS), "z_published_gate": Z_PUBLISHED,
        "sham": {}, "real": {}, "excess": {},
    }
    for label, thr in [("published_gate", Z_PUBLISHED)] + [(f"z>={z}", z) for z in Z_GRID]:
        sh = reversal_stats({s: sham[s]["eff"] for s in STATES},
                            {s: sham[s]["se"] for s in STATES}, thr)
        rl = reversal_stats({s: real[s]["eff"] for s in STATES},
                            {s: real[s]["se"] for s in STATES}, thr)
        out["sham"][label] = sh
        out["real"][label] = rl
        out["excess"][label] = {
            "real_minus_sham_rate": rl["reversal_rate"] - sh["reversal_rate"],
            "expected_noise_reversals_at_real_eligibility":
                float(sh["reversal_rate"] * rl["both_significant"]),
            "observed_minus_expected":
                float(rl["reversing"] - sh["reversal_rate"] * rl["both_significant"]),
        }
    Path(a.out).write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
