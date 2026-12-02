#!/usr/bin/env python
"""Authoritative eligibility universe for the Rest-versus-Stim48hr census.

The eligibility gate belongs to the pooled upstream DE object, not to a derived
architecture table.  A frozen TSV may be supplied for compute environments that
do not hold the 16 GB pooled object; that TSV is validated by its deterministic
candidate-set digest and by the two known edge-case regulators (CARD6 and MCAT).
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
from pathlib import Path

import h5py
import numpy as np
import pandas as pd


EXPECTED_N = 618
REQUIRED_SYMBOLS = {"CARD6", "MCAT"}


def _dec(values):
    return np.array([
        value.decode() if isinstance(value, bytes) else str(value)
        for value in values
    ])


def _read_col(group, name):
    value = group[name]
    if isinstance(value, h5py.Group):
        return _dec(value["categories"][:])[value["codes"][:]]
    return _dec(value[:]) if value.dtype.kind in "OS" else value[:]


def _digest(table):
    payload = "\n".join(
        f"{row.regulator_id}\t{row.regulator_symbol}"
        for row in table.sort_values("regulator_id").itertuples(index=False)
    )
    return hashlib.sha256(payload.encode()).hexdigest()


def _validate(table):
    required = {"regulator_id", "regulator_symbol"}
    missing = required - set(table.columns)
    if missing:
        raise ValueError(f"candidate universe lacks columns: {sorted(missing)}")
    if table.regulator_id.duplicated().any():
        dup = table.loc[table.regulator_id.duplicated(), "regulator_id"].tolist()
        raise ValueError(f"duplicate regulator IDs in candidate universe: {dup[:5]}")
    if len(table) != EXPECTED_N:
        raise ValueError(f"expected {EXPECTED_N} eligible regulators, found {len(table)}")
    symbols = set(table.regulator_symbol.astype(str))
    absent = REQUIRED_SYMBOLS - symbols
    if absent:
        raise ValueError(f"candidate universe is stale; missing {sorted(absent)}")


def derive_from_h5(path, min_downstream=50):
    """Derive the exact two-state eligibility intersection from upstream obs."""
    path = Path(path).expanduser().resolve()
    with h5py.File(path, "r") as handle:
        obs = handle["obs"]
        condition = _read_col(obs, "culture_condition")
        regulator_id = _read_col(obs, "target_contrast").astype(str)
        regulator_symbol = _read_col(obs, "target_contrast_gene_name").astype(str)
        on_target = _read_col(obs, "ontarget_significant").astype(bool)
        n_downstream = np.nan_to_num(
            _read_col(obs, "n_downstream").astype(float), nan=-np.inf
        )

    by_state = {}
    for state in ("Rest", "Stim48hr"):
        mask = (condition == state) & on_target & (n_downstream >= min_downstream)
        state_table = pd.DataFrame({
            "regulator_id": regulator_id[mask],
            "regulator_symbol": regulator_symbol[mask],
            f"n_downstream_{state}": n_downstream[mask].astype(int),
        })
        if state_table.regulator_id.duplicated().any():
            raise ValueError(f"upstream H5 has duplicate {state} rows for a regulator")
        by_state[state] = state_table

    table = by_state["Rest"].merge(
        by_state["Stim48hr"],
        on=["regulator_id", "regulator_symbol"],
        how="inner",
        validate="one_to_one",
    ).sort_values("regulator_id").reset_index(drop=True)
    _validate(table)
    meta = {
        "definition": (
            "ontarget_significant == true and n_downstream >= 50 in both "
            "Rest and Stim48hr"
        ),
        "source_kind": "upstream_h5_obs",
        "source": str(path),
        "n_candidates": len(table),
        "candidate_sha256": _digest(table),
        "required_symbols_present": sorted(REQUIRED_SYMBOLS),
    }
    return table, meta


def load_candidate_universe(default_h5):
    """Load directly from H5, or a validated H5-derived snapshot when requested."""
    frozen = os.environ.get("CODEG_CANDIDATE_UNIVERSE_TSV")
    if not frozen:
        pooled = os.environ.get("CODEG_POOLED_DE_H5", str(default_h5))
        return derive_from_h5(pooled)

    frozen_path = Path(frozen).expanduser().resolve()
    table = pd.read_csv(frozen_path, sep="\t")
    _validate(table)
    digest = _digest(table)
    manifest_path = frozen_path.with_suffix(".manifest.json")
    if not manifest_path.exists():
        raise FileNotFoundError(f"frozen candidate manifest missing: {manifest_path}")
    manifest = json.loads(manifest_path.read_text())
    if manifest.get("candidate_sha256") != digest:
        raise ValueError("frozen candidate TSV does not match its H5-derived manifest")
    meta = dict(manifest)
    meta.update({
        "source_kind": "validated_h5_derived_snapshot",
        "snapshot": str(frozen_path),
        "n_candidates": len(table),
    })
    return table.sort_values("regulator_id").reset_index(drop=True), meta


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--h5", required=True)
    parser.add_argument("--out", required=True)
    args = parser.parse_args()
    table, meta = derive_from_h5(args.h5)
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    table.to_csv(out, sep="\t", index=False)
    out.with_suffix(".manifest.json").write_text(json.dumps(meta, indent=2) + "\n")
    print(f"wrote {out}: {len(table)} eligible regulators ({meta['candidate_sha256']})")


if __name__ == "__main__":
    main()
