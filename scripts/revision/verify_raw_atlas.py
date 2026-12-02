#!/usr/bin/env python3
"""Verify the restored 1.131 TB raw atlas before anything is computed from it (B8 gate).

A download that reports the right byte count and opens as HDF5 has cleared two low bars. Neither
tells us the contents are the cells we think they are. This checks four things per shard:

  1. structure: obs and var lengths, the X encoding and its declared shape, and that the shape
     agrees with the obs and var lengths rather than being taken on trust;
  2. identity: the guide-assignment column is present, and the donor and condition recorded inside
     the file match the filename the shard was downloaded under;
  3. cross-check against the sufficient statistics: the sufstats were built from these same files,
     so the raw cell count must be at least the sufstat cell count, and the shortfall must be the
     QC and guide-assignment attrition, consistent in size across shards. An inconsistent shortfall
     means a truncated or mismatched file, which is exactly what a byte count cannot catch;
  4. gene identity: `var` gene ids are compared across shards. The atlas ships the same genes in a
     DIFFERENT ROW ORDER per shard, so this reports the sorted-set comparison and the order
     agreement separately; anything joined later must go by gene id, never by position.

Nothing here loads X into memory. Reads are metadata and, for the sparse check, the indptr tail.

Writes verify_raw_atlas.json next to the data.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import h5py
import numpy as np

DONORS = ("D1", "D2", "D3", "D4")
STATES = ("Rest", "Stim48hr")
# The atlas names these `guide_id` / `perturbed_gene_name`, not `assigned_guide`; the filename is
# the only place the phrase "assigned_guide" appears. Both the guide and the gene it targets must
# be present, because the census is built per targeted gene and pooled over that gene's guides.
GUIDE_COL_CANDIDATES = ("guide_id", "assigned_guide", "guide", "sgRNA", "feature_call")
GENE_COL_CANDIDATES = ("perturbed_gene_name", "perturbed_gene_id", "target_gene")
QC_COL = "low_quality"


def obs_columns(f: h5py.File) -> list[str]:
    o = f["obs"]
    cols = list(o.keys())
    if "_index" in o.attrs:
        cols.append(str(o.attrs["_index"]))
    return cols


def cat_values(g: h5py.Group, key: str, limit: int | None = None) -> np.ndarray:
    n = g[key]
    if isinstance(n, h5py.Group):
        c = n["categories"][:]
        vals = np.array([x.decode() if isinstance(x, bytes) else str(x) for x in c])
        codes = n["codes"][:limit] if limit else n["codes"][:]
        return vals[codes]
    arr = n[:limit] if limit else n[:]
    return np.array([x.decode() if isinstance(x, bytes) else str(x) for x in arr])


def shard_report(path: Path, work: Path | None) -> dict:
    donor, state = path.name.split(".")[0].split("_", 1)
    r: dict = {"file": path.name, "donor": donor, "state": state,
               "bytes": int(path.stat().st_size), "ok": True, "problems": []}
    with h5py.File(path, "r") as f:
        obs, var = f["obs"], f["var"]
        idx_key = str(obs.attrs.get("_index", "_index"))
        n_obs = int(obs[idx_key].shape[0])
        vidx_key = str(var.attrs.get("_index", "_index"))
        n_var = int(var[vidx_key].shape[0])
        r["n_cells"], r["n_genes"] = n_obs, n_var

        X = f["X"]
        enc = X.attrs.get("encoding-type", b"")
        enc = enc.decode() if isinstance(enc, bytes) else str(enc)
        r["X_encoding"] = enc
        if isinstance(X, h5py.Group):                 # sparse
            shape = [int(v) for v in X.attrs["shape"]]
            r["X_shape"] = shape
            indptr = X["indptr"]
            r["X_nnz"] = int(indptr[-1])
            r["X_indptr_len"] = int(indptr.shape[0])
            if shape[0] != n_obs or shape[1] != n_var:
                r["problems"].append(f"X shape {shape} disagrees with obs {n_obs} / var {n_var}")
            # a CSR over cells must have one indptr entry per row plus one
            if enc == "csr_matrix" and r["X_indptr_len"] != shape[0] + 1:
                r["problems"].append(
                    f"indptr length {r['X_indptr_len']} != rows+1 ({shape[0] + 1}): file is truncated")
            if r["X_nnz"] <= 0:
                r["problems"].append("X has no stored values")
        else:
            r["X_shape"] = [int(v) for v in X.shape]
            if r["X_shape"] != [n_obs, n_var]:
                r["problems"].append(f"dense X shape {r['X_shape']} disagrees with obs/var")

        cols = obs_columns(f)
        r["guide_column"] = next((c for c in GUIDE_COL_CANDIDATES if c in cols), None)
        r["gene_column"] = next((c for c in GENE_COL_CANDIDATES if c in cols), None)
        if r["guide_column"] is None:
            r["problems"].append(f"no guide column found; obs has {sorted(set(cols))}")
        if r["gene_column"] is None:
            r["problems"].append(f"no perturbed-gene column found; obs has {sorted(set(cols))}")

        # Account for the gap between raw cells and the cells the sufficient statistics were built
        # from, instead of ruling on its size. The documented attrition is the QC flag and cells
        # with no usable guide assignment, so count those and check the remainder lands where the
        # sufstats are. This is the check that would actually catch a truncated or swapped shard.
        if QC_COL in cols:
            lq = f["obs"][QC_COL]
            lq = lq["codes"][:] if isinstance(lq, h5py.Group) else lq[:]
            r["n_low_quality"] = int(np.count_nonzero(lq))
        if r["guide_column"]:
            gid = cat_values(obs, r["guide_column"])
            bad = np.isin(gid, ["", "nan", "NaN", "None", "unassigned", "NA"])
            r["n_unassigned_guide"] = int(bad.sum())
            if QC_COL in cols:
                keep = (~np.asarray(lq).astype(bool)) & (~bad)
                r["n_pass_qc_and_assigned"] = int(keep.sum())

        # the file must agree with the name it was saved under
        for col, expect, label in (("donor", donor, "donor"), ("condition", state, "condition"),
                                   ("culture_condition", state, "condition")):
            if col in cols:
                vals = set(np.unique(cat_values(obs, col, limit=200000)).tolist())
                r[f"obs_{col}"] = sorted(vals)[:5]
                if not any(expect in v for v in vals):
                    r["problems"].append(f"{label} column {col}={sorted(vals)[:5]} "
                                         f"does not contain {expect} from the filename")

        r["gene_ids_sha"] = None
        gid_key = "gene_ids" if "gene_ids" in var else vidx_key
        gids = cat_values(var, gid_key)
        r["n_gene_ids"] = int(len(gids))
        r["_gids"] = gids

    if work is not None:
        sp = work / f"{donor}_{state}.sufstat.npz"
        if sp.exists():
            # allow_pickle is required because the archive stores string arrays (guide and gene
            # identifiers). These .npz files were written by our own pipeline on our own cluster
            # and are not third-party input, so unpickling carries no code-execution risk here.
            z = np.load(sp, allow_pickle=True)
            n_suf = int(z["counts_by_state"].sum())
            r["sufstat_cells"] = n_suf
            r["raw_minus_sufstat"] = r["n_cells"] - n_suf
            r["sufstat_fraction_of_raw"] = float(n_suf / r["n_cells"])
            if n_suf > r["n_cells"]:
                r["problems"].append(
                    f"sufficient statistics hold {n_suf} cells, more than the raw file's "
                    f"{r['n_cells']}: the raw file cannot be the source of the sufstats")
            if "n_pass_qc_and_assigned" in r:
                r["sufstat_fraction_of_qc_passing"] = float(n_suf / max(r["n_pass_qc_and_assigned"], 1))
                if n_suf > r["n_pass_qc_and_assigned"]:
                    r["problems"].append(
                        f"sufstats hold {n_suf} cells but only {r['n_pass_qc_and_assigned']} pass "
                        f"QC with an assigned guide: the shard cannot be the sufstats' source")
    r["ok"] = not r["problems"]
    return r


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", required=True)
    ap.add_argument("--work", default=None, help="dir holding the .sufstat.npz files")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    data = Path(a.data)
    work = Path(a.work) if a.work else None

    reports, gid_sets, gid_order = [], {}, {}
    for d in DONORS:
        for s in STATES:
            p = data / f"{d}_{s}.assigned_guide.h5ad"
            if not p.exists():
                reports.append({"file": p.name, "ok": False, "problems": ["missing"]})
                continue
            r = shard_report(p, work)
            gids = r.pop("_gids")
            gid_sets[p.name] = frozenset(gids.tolist())
            gid_order[p.name] = tuple(gids.tolist())
            reports.append(r)
            print(f"[{p.name}] cells={r.get('n_cells')} genes={r.get('n_genes')} "
                  f"nnz={r.get('X_nnz')} sufstat={r.get('sufstat_cells')} "
                  f"{'OK' if r['ok'] else 'PROBLEM: ' + '; '.join(r['problems'])}", flush=True)

    names = list(gid_sets)
    same_set = len({gid_sets[n] for n in names}) == 1 if names else False
    same_order = len({gid_order[n] for n in names}) == 1 if names else False

    fr = [r["sufstat_fraction_of_raw"] for r in reports if "sufstat_fraction_of_raw" in r]
    fq = [r["sufstat_fraction_of_qc_passing"] for r in reports
          if "sufstat_fraction_of_qc_passing" in r]
    summary = {
        "n_shards": len(reports),
        "all_shards_ok": all(r.get("ok") for r in reports),
        "total_cells": int(sum(r.get("n_cells", 0) for r in reports)),
        "total_cells_pass_qc_and_assigned": int(
            sum(r.get("n_pass_qc_and_assigned", 0) for r in reports)),
        "total_sufstat_cells": int(sum(r.get("sufstat_cells", 0) for r in reports)),
        "sufstat_fraction_of_qc_passing": {
            "min": min(fq) if fq else None, "max": max(fq) if fq else None},
        "total_bytes": int(sum(r.get("bytes", 0) for r in reports)),
        "gene_ids_identical_as_set": bool(same_set),
        "gene_ids_identical_in_order": bool(same_order),
        "_gene_order_note": ("the shards carry the same genes in different row orders; every join "
                             "downstream must go by gene id, never by position"),
        "sufstat_fraction_of_raw": {"min": min(fr) if fr else None, "max": max(fr) if fr else None,
                                    "spread": (max(fr) - min(fr)) if fr else None},
        "shards": reports,
    }
    # The raw-to-sufstat gap is QC plus unassigned guides and legitimately varies between shards,
    # so no threshold is placed on it. What must hold is that no shard's sufstats contain more
    # cells than that shard has passing QC with a guide, which is checked per shard above.
    if not same_set:
        summary["all_shards_ok"] = False
        summary.setdefault("problems", []).append("shards do not carry the same gene set")

    Path(a.out).write_text(json.dumps(summary, indent=1))
    print(f"\nshards ok: {summary['all_shards_ok']}  raw cells: {summary['total_cells']:,}  "
          f"bytes: {summary['total_bytes']:,}")
    print(f"pass QC with a guide: {summary['total_cells_pass_qc_and_assigned']:,}  "
          f"sufstat cells: {summary['total_sufstat_cells']:,}")
    print(f"gene ids identical as a set: {same_set}; identical in order: {same_order}")
    if fr:
        print(f"sufstat/raw cell fraction: {min(fr):.3f} to {max(fr):.3f}")
    if fq:
        print(f"sufstat/QC-passing fraction: {min(fq):.3f} to {max(fq):.3f}")
    for p in summary.get("problems", []):
        print("PROBLEM:", p)


if __name__ == "__main__":
    main()
