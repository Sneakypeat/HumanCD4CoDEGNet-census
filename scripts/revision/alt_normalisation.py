#!/usr/bin/env python3
"""B8: do the reversals survive a different normalisation? (R2 concern 4, R3 major 5)

Reviewer 2's request, which we accepted as stated: "recompute effects for a subset of regulators
with alternative normalisation and see whether the reversals survive. Options include size factors
from stable housekeeping genes, or effects on raw counts with cell-number offsets."

Why it matters. Every effect in the census is a ratio of per-cell expression scaled to total UMI.
If a knockdown changes how much RNA a cell makes, total-UMI scaling moves every gene in that cell
by the same factor. If that factor differs between rest and 48 hours, a gene's effect can change
sign for no reason other than the denominator. Total-UMI normalisation would then be manufacturing
reversals. It matters in this atlas in particular: activated control cells carry up to 57% more
UMI than resting ones (log2 shift 0.11 to 0.65 by donor). The test is to compute the same effects
with denominators that do not depend on total UMI and see whether the reversals are still there.

Three normalisations, one estimator, so the only thing that changes between them is the
denominator:

  CP10K  counts x 10,000 / total UMI of the cell. This is what the sufficient statistics hold and
         is the reference arm. It is NOT the published pipeline (DESeq2 on pseudobulk), so it is
         anchored to the published effects by correlation, and every comparison is made against
         THIS arm rather than against the published numbers.
  HK     counts x C / (UMI over a housekeeping set) for the cell, with the set built per regulator.
         See HOUSEKEEPING below.
  RAW    counts, unscaled; the effect is the ratio of mean raw UMI per cell, which is the
         "raw counts with cell-number offsets" option. No per-cell denominator at all.

HOUSEKEEPING. A first version required housekeeping genes to lie outside the whole census and to
move less than 0.1 log2 units between rest and 48 hours. Only 22 genes qualified and the run
stopped at its own gate. Both requirements were wrong for this atlas: nearly every well-expressed
gene is a census target (the 9,553 genes carried in the sufficient statistics are all census
genes), and T-cell activation is broad (median |log2 48h/rest| among those genes is 0.50; only
1,095 of 9,550 move less than 0.1). The criterion was not loosened until something passed.
Instead the reason for the exclusion was made exact. A gene can only bias regulator g's
denominator if g itself changes that gene, so:

  * a shared pool of the N_HK most activation-stable genes, ranked by |log2 48h/rest| in the
    control cells, among genes expressed in every shard (control mean >= 1 CP10K), excluding
    mitochondrial and ribosomal genes and every knocked-down census regulator;
  * for each regulator g, HK_g = that pool minus g's own census targets. Both g's cells and the
    control cells it is compared against are scaled by HK_g, so g never appears in its own
    denominator. Every HK_g must keep at least MIN_HK genes.

The largest |log2 48h/rest| admitted to the pool is reported. Activation-dependence of the pool
does not by itself bias an effect, since every effect is a within-state ratio of perturbed to
control cells sharing one denominator definition; what would bias it is the perturbation changing
the denominator, which is what the per-regulator exclusion removes for every gene the census
records the regulator as changing.

Estimator, identical in all three arms: per donor, log2 of the perturbation's mean per cell over
the non-targeting pool's mean per cell; across the four donors, the mean and its standard error.
A zero mean on either side is not estimable (NaN), and an edge must be estimable in all four.

Regulator subset, fixed by rule before any effect is computed and written to the output with
the reason each regulator was chosen:
  * the seven focal regulators named in the manuscript;
  * the fifteen census regulators with a reversal whose knockdown shifts total UMI per cell the
    most, in either direction. These are the regulators the artefact would hit hardest, so a
    survival rate measured on them is a worst case, not an average;
  * fifteen further regulators drawn at random, with a fixed seed, from those carrying at least
    five reversals, so the result is not only about the extremes.

Cell selection, the guide-to-gene map and every structural check come from the production
`atlas_extract.py` that built the sufficient statistics, imported rather than re-derived; it
carries the traps this atlas sets (gene order differing by shard, the guide_type code -1 cells,
multi-guide cells hiding in guide_group, condition-correlated low_quality).

Pass 1 (control expression over all genes, and the UMI shift per regulator) is cached to
--pass1-cache so that a failure after it costs nothing to re-run.

Writes alt_normalisation.json and alt_normalisation_edges.csv.gz
"""
from __future__ import annotations

import argparse
import json
import re
import sys
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

DONORS = ("D1", "D2", "D3", "D4")
STATES = ("Rest", "Stim48hr")
SEED = 20261124
FOCAL = ("CCNC", "TADA2B", "SGF29", "ARNT", "AHR", "MED12", "NCKAP1L")
N_RNA_SHIFT = 15
N_RANDOM = 15
MIN_REV_RANDOM = 5
N_HK = 500
MIN_HK = 200
HK_EXCLUDE = re.compile(r"^(MT-|RPL|RPS|MRPL|MRPS)")
NORMS = ("CP10K", "HK", "RAW")
Z_PUBLISHED = 2.016420289755535
MIN_NTC_CELLS = 10_000      # real shards carry 74k-88k; a module constant so the test can lower it


def read_rows(handle: h5py.File, indptr: np.ndarray, rows: np.ndarray):
    """Yield (row, indices, values) for the requested CSR rows, in ascending order.

    The shards are uncompressed with small chunks, so per-row slices are cheap; rows are sorted
    first so consecutive reads move forward through the file.
    """
    data, indices = handle["X/data"], handle["X/indices"]
    for r in np.sort(rows):
        lo, hi = int(indptr[r]), int(indptr[r + 1])
        if hi > lo:
            yield int(r), indices[lo:hi], data[lo:hi]


def var_index(h: h5py.File, AX) -> np.ndarray:
    ik = h["var"].attrs.get("_index", "_index")
    ik = ik.decode() if isinstance(ik, bytes) else ik
    return AX.decode(h["var"][ik][:])


def pass1(data: Path, shards, sym2ensg: dict, AX) -> dict:
    """Control expression over every gene, and each regulator's total-UMI shift, per shard."""
    shift_rows, ntc_means = [], {}
    var_names = var_sym = var_mt = None
    for donor, state in shards:
        with h5py.File(data / f"{donor}_{state}.assigned_guide.h5ad", "r") as h:
            vids = var_index(h, AX)
            if var_names is None:
                var_names = vids
                var_sym = AX.decode(h["var"]["gene_name"][:])
                var_mt = h["var"]["mt"][:].astype(bool)
            # gene order differs by shard: everything is re-keyed to the first shard's order
            col_to_ref = pd.Series(np.arange(len(var_names)), index=var_names).loc[vids].to_numpy()

            indptr = h["X/indptr"][:]
            sel = AX.cell_selection(h, donor, state, len(indptr) - 1)
            total = h["obs/total_counts"][:].astype(np.float64)
            pert = AX.read_categorical(h, "perturbed_gene_id")

            ntc_rows = np.flatnonzero(sel["is_ntc"])
            ko = sel["is_ko"]
            ntc_umi = float(total[ntc_rows].mean())
            # factorise once; 617 string comparisons over ~3M cells per shard is needless work
            codes, uniques = pd.factorize(pert)
            code_of = {u: i for i, u in enumerate(uniques)}
            ko_codes = np.where(ko, codes, -1)
            per_code_sum = np.bincount(ko_codes[ko_codes >= 0], weights=total[ko_codes >= 0],
                                       minlength=len(uniques))
            per_code_n = np.bincount(ko_codes[ko_codes >= 0], minlength=len(uniques))
            for g, eg in sym2ensg.items():
                c = code_of.get(eg)
                if c is not None and per_code_n[c] > 0:
                    shift_rows.append({"gene": g, "donor": donor, "state": state,
                                       "n_cells": int(per_code_n[c]),
                                       "log2_umi_shift": float(np.log2(
                                           per_code_sum[c] / per_code_n[c] / ntc_umi))})

            # CP10K with the atlas's own total_counts, the denominator the sufstats used
            acc = np.zeros(len(var_names))
            for r, idx, val in read_rows(h, indptr, ntc_rows):
                acc[col_to_ref[idx]] += val * (1e4 / total[r])
            ntc_means[f"{donor}|{state}"] = acc / len(ntc_rows)
            print(f"[pass1 {donor}_{state}] ntc={len(ntc_rows)} mean UMI={ntc_umi:.0f}", flush=True)
    return {"var_names": var_names, "var_sym": var_sym, "var_mt": var_mt,
            "ntc_means": ntc_means, "shift": pd.DataFrame(shift_rows)}


def save_pass1(p1: dict, path: Path) -> None:
    keys = sorted(p1["ntc_means"])
    np.savez(path, var_names=p1["var_names"].astype(str), var_sym=p1["var_sym"].astype(str),
             var_mt=p1["var_mt"], ntc_keys=np.array(keys, dtype=str),
             ntc_means=np.vstack([p1["ntc_means"][k] for k in keys]))
    p1["shift"].to_csv(path.with_suffix(".shift.csv"), index=False)


def load_pass1(path: Path) -> dict:
    z = np.load(path)                      # plain numeric and unicode arrays, no pickle
    keys = z["ntc_keys"].astype(str)
    return {"var_names": z["var_names"].astype(str), "var_sym": z["var_sym"].astype(str),
            "var_mt": z["var_mt"].astype(bool),
            "ntc_means": {k: z["ntc_means"][i] for i, k in enumerate(keys)},
            "shift": pd.read_csv(path.with_suffix(".shift.csv"))}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", required=True)
    ap.add_argument("--extract-dir", required=True, help="dir holding the production atlas_extract.py")
    ap.add_argument("--edges", required=True)
    ap.add_argument("--enrichment", required=True, help="per_regulator_enrichment_all.csv")
    ap.add_argument("--ensg-map", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--pass1-cache", default=None, help="npz; reused if it exists")
    a = ap.parse_args()

    sys.path.insert(0, a.extract_dir)
    import atlas_extract as AX  # noqa: E402  production cell selection, imported not re-derived

    rng = np.random.default_rng(SEED)
    E = pd.read_csv(a.edges)
    E = E[~E.is_self.astype(bool)].copy()
    assert len(E) == 83489 and int((E.kind == "rev").sum()) == 4379
    enr = pd.read_csv(a.enrichment)
    emap = pd.read_csv(a.ensg_map)
    sym2ensg = dict(zip(emap.gene, emap.regulator_ensg))
    regulator_ensg = set(emap.regulator_ensg)

    data = Path(a.data)
    shards = [(d, s) for d in DONORS for s in STATES]

    # ------------------------------------------------------------------ pass 1 (cached)
    cache = Path(a.pass1_cache) if a.pass1_cache else None
    if cache is not None and cache.exists():
        p1 = load_pass1(cache)
        print(f"[pass1] reused cache {cache}", flush=True)
    else:
        p1 = pass1(data, shards, sym2ensg, AX)
        if cache is not None:
            save_pass1(p1, cache)
            print(f"[pass1] cached to {cache}", flush=True)
    var_names, var_sym, var_mt = p1["var_names"], p1["var_sym"], p1["var_mt"]
    ntc_means = {tuple(k.split("|")): v for k, v in p1["ntc_means"].items()}
    shift_g = p1["shift"].groupby("gene").log2_umi_shift.mean()
    tgt_ref = pd.Series(np.arange(len(var_names)), index=var_names)

    # ------------------------------------------------------------------ housekeeping pool
    M = np.vstack([ntc_means[k] for k in shards])                  # (8, genes)
    expressed = (M >= 1.0).all(axis=0)
    lr = np.mean([np.log2((ntc_means[(d, "Stim48hr")] + 1e-3) / (ntc_means[(d, "Rest")] + 1e-3))
                  for d in DONORS], axis=0)
    not_regulator = ~np.isin(var_names, list(regulator_ensg))
    not_mt_ribo = np.array([(not mt) and not HK_EXCLUDE.match(sym or "")
                            for mt, sym in zip(var_mt, var_sym)])
    pool_ok = expressed & not_regulator & not_mt_ribo
    assert pool_ok.sum() >= N_HK, f"only {int(pool_ok.sum())} genes eligible for the pool"
    order = np.argsort(np.where(pool_ok, np.abs(lr), np.inf))
    hk_ix = np.sort(order[:N_HK])
    hk_max_abs_lr = float(np.abs(lr[hk_ix]).max())
    print(f"[hk pool] {int(pool_ok.sum())} eligible; {len(hk_ix)} most activation-stable kept; "
          f"largest |log2 48h/rest| admitted {hk_max_abs_lr:.3f}", flush=True)

    # ------------------------------------------------------------------ regulator subset, by rule
    with_rev = set(enr.loc[enr.n_inv > 0, "gene"])
    chosen, why = [], {}
    for g in FOCAL:
        assert g in sym2ensg, g
        chosen.append(g); why[g] = "focal"
    ranked = shift_g[shift_g.index.isin(with_rev)].abs().sort_values(ascending=False)
    for g in ranked.index:
        if len([x for x in chosen if why[x] == "rna_shift"]) >= N_RNA_SHIFT:
            break
        if g not in why:
            chosen.append(g); why[g] = "rna_shift"
    pool = sorted(set(enr.loc[enr.n_inv >= MIN_REV_RANDOM, "gene"]) - set(why))
    for g in rng.choice(pool, size=min(N_RANDOM, len(pool)), replace=False):
        chosen.append(str(g)); why[str(g)] = "random"
    chosen_ensg = {sym2ensg[g]: g for g in chosen}
    gi_of = {g: i for i, g in enumerate(chosen)}
    print(f"[subset] {len(chosen)} regulators: "
          f"{sum(v == 'focal' for v in why.values())} focal, "
          f"{sum(v == 'rna_shift' for v in why.values())} largest RNA shift, "
          f"{sum(v == 'random' for v in why.values())} random", flush=True)

    ES = E[E.regulator.isin(chosen)].copy()
    assert ES.target_ensg.isin(tgt_ref.index).all()
    sub_targets = sorted(ES.target_ensg.unique())
    t_ref = tgt_ref.loc[sub_targets].to_numpy()                    # targets in reference order

    # per-regulator housekeeping set: the pool minus that regulator's own census targets
    hk_set = set(hk_ix.tolist())
    excl_ref, hk_size = {}, {}
    for g in chosen:
        own = set(tgt_ref.loc[E.loc[E.regulator == g, "target_ensg"].unique()].tolist())
        excl_ref[g] = np.array(sorted(hk_set & own), dtype=np.int64)
        hk_size[g] = len(hk_set) - len(excl_ref[g])
        assert hk_size[g] >= MIN_HK, (
            f"{g}: only {hk_size[g]} housekeeping genes left after removing its own targets")
    print(f"[hk per regulator] size {min(hk_size.values())} to {max(hk_size.values())} "
          f"(pool {len(hk_ix)})", flush=True)

    # ------------------------------------------------------------------ pass 2: effects
    G = len(chosen)
    eff = {n: {s: {g: [] for g in chosen} for s in STATES} for n in NORMS}
    hk_zero = 0
    for donor, state in shards:
        with h5py.File(data / f"{donor}_{state}.assigned_guide.h5ad", "r") as h:
            vids = var_index(h, AX)
            col_to_ref = tgt_ref.loc[vids].to_numpy()
            is_hk_col = np.isin(col_to_ref, hk_ix)
            excl_mask = np.zeros((G, len(vids)), dtype=bool)        # (regulators, shard cols)
            for g in chosen:
                excl_mask[gi_of[g]] = np.isin(col_to_ref, excl_ref[g])
            ref_to_sub = np.full(len(var_names), -1)
            ref_to_sub[t_ref] = np.arange(len(t_ref))

            indptr = h["X/indptr"][:]
            sel = AX.cell_selection(h, donor, state, len(indptr) - 1)
            pert = AX.read_categorical(h, "perturbed_gene_id")
            total = h["obs/total_counts"][:].astype(np.float64)

            # controls: one CP10K and RAW accumulator, and one HK accumulator PER REGULATOR,
            # because each regulator's denominator excludes its own targets
            n_ntc = 0
            c_cp = np.zeros(len(t_ref)); c_raw = np.zeros(len(t_ref))
            c_hk = np.zeros((G, len(t_ref)))
            for r, idx, val in read_rows(h, indptr, np.flatnonzero(sel["is_ntc"])):
                v64 = val.astype(np.float64)
                hk_full = float(v64[is_hk_col[idx]].sum())
                hk_g = hk_full - excl_mask[:, idx] @ v64              # (regulators,)
                if (hk_g <= 0).any():
                    hk_zero += 1
                    continue
                sub = ref_to_sub[col_to_ref[idx]]
                keep = sub >= 0
                s, v = sub[keep], v64[keep]
                c_cp[s] += v * (1e4 / total[r])
                c_raw[s] += v
                c_hk[:, s] += np.outer(1e3 / hk_g, v)
                n_ntc += 1
            assert n_ntc >= MIN_NTC_CELLS, n_ntc

            ncell = {}
            for eg, g in chosen_ensg.items():
                gi = gi_of[g]
                k_cp = np.zeros(len(t_ref)); k_raw = np.zeros(len(t_ref)); k_hk = np.zeros(len(t_ref))
                used = 0
                rows = np.flatnonzero(sel["is_ko"] & (pert == eg))
                for r, idx, val in read_rows(h, indptr, rows):
                    v64 = val.astype(np.float64)
                    hk_tot = float(v64[is_hk_col[idx] & ~excl_mask[gi, idx]].sum())
                    if hk_tot <= 0:
                        hk_zero += 1
                        continue
                    sub = ref_to_sub[col_to_ref[idx]]
                    keep = sub >= 0
                    s, v = sub[keep], v64[keep]
                    k_cp[s] += v * (1e4 / total[r])
                    k_raw[s] += v
                    k_hk[s] += v * (1e3 / hk_tot)
                    used += 1
                ncell[g] = used
                for n, kk, cc in (("CP10K", k_cp, c_cp), ("RAW", k_raw, c_raw),
                                  ("HK", k_hk, c_hk[gi])):
                    if used == 0:
                        eff[n][state][g].append(np.full(len(t_ref), np.nan))
                        continue
                    # A zero mean on either side is not estimable. With a pseudocount it would be
                    # about -30, and the exact value would depend on each arm's SCALE (CP10K, HK
                    # and RAW differ by orders of magnitude), so two arms that should agree would
                    # differ by log2 of the scale ratio on every such edge. Found by the planted
                    # control in test_alt_normalisation.py.
                    with np.errstate(divide="ignore", invalid="ignore"):
                        e = np.log2((kk / used) / (cc / n_ntc))
                    e[(kk <= 0) | (cc <= 0)] = np.nan
                    eff[n][state][g].append(e)
            print(f"[pass2 {donor}_{state}] ntc={n_ntc} "
                  f"median cells/regulator={int(np.median([ncell[g] for g in chosen]))}",
                  flush=True)

    # ------------------------------------------------------------------ edges and verdicts
    t_pos = {t: i for i, t in enumerate(sub_targets)}
    rows_out = []
    for _, e in ES.iterrows():
        rec = {"regulator": e.regulator, "target_ensg": e.target_ensg, "kind": e.kind,
               "why": why[e.regulator], "pub_lfc_Rest": e.lfc_Rest, "pub_lfc_Stim48": e.lfc_Stim48}
        j = t_pos[e.target_ensg]
        for n in NORMS:
            for s in STATES:
                v = np.array([d[j] for d in eff[n][s][e.regulator]])
                ok = np.isfinite(v)
                if ok.sum() == len(DONORS):
                    rec[f"{n}_{s}"] = float(v.mean())
                    rec[f"{n}_{s}_se"] = float(v.std(ddof=1) / np.sqrt(len(v)))
                else:
                    rec[f"{n}_{s}"] = np.nan
                    rec[f"{n}_{s}_se"] = np.nan
        rows_out.append(rec)
    R = pd.DataFrame(rows_out)
    R.to_csv(Path(a.out).with_name(Path(a.out).stem + "_edges.csv.gz"), index=False)

    out = {"_what": "census reversals re-estimated under three normalisations",
           "_reference_arm": "CP10K under the same estimator; the published DESeq2 lfc is the anchor",
           "n_regulators": len(chosen),
           "regulators": [{"gene": g, "why": why[g], "log2_umi_shift": float(shift_g.get(g, np.nan)),
                           "hk_genes_used": int(hk_size[g])} for g in chosen],
           "housekeeping": {"pool_eligible": int(pool_ok.sum()), "pool_size": int(len(hk_ix)),
                            "max_abs_log2_stim_over_rest": hk_max_abs_lr,
                            "per_regulator_min": int(min(hk_size.values())),
                            "per_regulator_max": int(max(hk_size.values())),
                            "cells_dropped_zero_hk_umi": int(hk_zero),
                            "pool_genes": sorted(var_sym[i] for i in hk_ix)},
           "control_umi_log2_stim_over_rest": {
               d: float(np.log2(ntc_means[(d, "Stim48hr")].sum() / ntc_means[(d, "Rest")].sum()))
               for d in DONORS},
           "n_edges": int(len(R)), "n_reversals": int((R.kind == "rev").sum()),
           "anchor": {}, "survival": {}}

    for s, pc in (("Rest", "pub_lfc_Rest"), ("Stim48hr", "pub_lfc_Stim48")):
        ok = R[f"CP10K_{s}"].notna()
        out["anchor"][s] = float(R.loc[ok, [f"CP10K_{s}", pc]].corr(method="spearman").iloc[0, 1])

    def verdicts(df: pd.DataFrame, n: str) -> dict:
        r, st = df[f"{n}_Rest"], df[f"{n}_Stim48hr"]
        zr, zs = r / df[f"{n}_Rest_se"], st / df[f"{n}_Stim48hr_se"]
        fin = r.notna() & st.notna()
        opp = fin & (np.sign(r) != np.sign(st))
        sig = fin & (zr.abs() >= Z_PUBLISHED) & (zs.abs() >= Z_PUBLISHED)
        rev, stab = df.kind == "rev", df.kind == "stable"
        # published sign at each endpoint kept, which is stricter than "opposite signs"
        keep_pub = fin & (np.sign(r) == np.sign(df.pub_lfc_Rest)) & \
            (np.sign(st) == np.sign(df.pub_lfc_Stim48))
        return {
            "rev_estimable": int((rev & fin).sum()),
            "rev_opposite_signs": float((rev & opp).sum() / max((rev & fin).sum(), 1)),
            "rev_both_published_signs_kept": float((rev & keep_pub).sum() / max((rev & fin).sum(), 1)),
            "rev_opposite_and_both_significant": int((rev & opp & sig).sum()),
            "stable_same_sign": float((stab & fin & ~opp).sum() / max((stab & fin).sum(), 1)),
        }

    for n in NORMS:
        out["survival"][n] = {"all": verdicts(R, n)}
        for grp in ("focal", "rna_shift", "random"):
            out["survival"][n][grp] = verdicts(R[R.why == grp], n)

    # agreement of the alternative arms with the reference arm, edge by edge
    out["agreement_with_CP10K"] = {}
    for n in ("HK", "RAW"):
        rec = {}
        for s in STATES:
            ok = R[f"CP10K_{s}"].notna() & R[f"{n}_{s}"].notna()
            rec[f"{s}_spearman"] = float(R.loc[ok, [f"CP10K_{s}", f"{n}_{s}"]].corr("spearman").iloc[0, 1])
            rec[f"{s}_sign_agreement"] = float((np.sign(R.loc[ok, f"CP10K_{s}"]) ==
                                                np.sign(R.loc[ok, f"{n}_{s}"])).mean())
        rv = R[R.kind == "rev"]
        both = rv[["CP10K_Rest", "CP10K_Stim48hr", f"{n}_Rest", f"{n}_Stim48hr"]].notna().all(axis=1)
        ref_opp = np.sign(rv.CP10K_Rest) != np.sign(rv.CP10K_Stim48hr)
        alt_opp = np.sign(rv[f"{n}_Rest"]) != np.sign(rv[f"{n}_Stim48hr"])
        rec["reversals_opposite_in_CP10K_that_stay_opposite"] = float(
            (both & ref_opp & alt_opp).sum() / max((both & ref_opp).sum(), 1))
        out["agreement_with_CP10K"][n] = rec

    Path(a.out).write_text(json.dumps(out, indent=1, default=float))
    print(f"\nanchor (CP10K vs published, Spearman): Rest {out['anchor']['Rest']:.3f}, "
          f"Stim48 {out['anchor']['Stim48hr']:.3f}")
    for n in NORMS:
        v = out["survival"][n]["all"]
        print(f"{n:6s} reversals opposite {v['rev_opposite_signs']:.3f}  "
              f"published signs kept {v['rev_both_published_signs_kept']:.3f}  "
              f"stable same-sign {v['stable_same_sign']:.3f}  (n_rev={v['rev_estimable']})")
        for grp in ("focal", "rna_shift", "random"):
            g = out["survival"][n][grp]
            print(f"    {grp:9s} opposite {g['rev_opposite_signs']:.3f} (n={g['rev_estimable']})")
    for n, rec in out["agreement_with_CP10K"].items():
        print(f"{n} vs CP10K: Rest rho {rec['Rest_spearman']:.3f}, Stim rho {rec['Stim48hr_spearman']:.3f}; "
              f"CP10K reversals that stay reversed {rec['reversals_opposite_in_CP10K_that_stay_opposite']:.3f}")


if __name__ == "__main__":
    main()
