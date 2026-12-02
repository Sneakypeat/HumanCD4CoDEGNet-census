#!/usr/bin/env python3
"""Step 4 preflight of the mechanism plan: is a direct-binding test feasible, and for which TFs?

Feasibility only. It counts census edges per TF regulator and inventories the ChIP-Atlas
experiments available for each TF by cell type. It never asks whether reversal edges are bound
more often than stable edges; that comparison waits for its own pre-specification.

TF universe: Lambert et al. 2018 (Cell 172:650), humantfs DatabaseExtract v1.01, "Is TF?" == Yes.
CBFB does not bind DNA itself; it is scored through its DNA-binding partners RUNX1 and RUNX3,
plus any CBFB ChIP. No other partner substitutions are made.
Eligible TF: >= 10 reversal and >= 30 stable non-self census edges.
ChIP-Atlas: hg38 target-gene tables (https://chip-atlas.dbcls.jp/data/hg38/target/<TF>.5.tsv);
only each table's header line is read, which lists one SRX|cell-type column per experiment.

Writes data/mechanism/direct_binding_preflight.json and _tfs.tsv
"""
from __future__ import annotations

import hashlib
import json
import re
import subprocess
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
CODEG = ROOT.parent
LAMBERT = CODEG / "data/external/lambert_2018/DatabaseExtract_v_1.01.csv"
CENSUS = ROOT / "data/census/census_master_edges.csv.gz"
OUT = ROOT / "data/mechanism/direct_binding_preflight.json"
OUT_TSV = ROOT / "data/mechanism/direct_binding_preflight_tfs.tsv"
CHIP_ATLAS = "https://chip-atlas.dbcls.jp/data/hg38/target/{}.5.tsv"
MIN_REV, MIN_STABLE = 10, 30
PARTNERS = {"CBFB": ["CBFB", "RUNX1", "RUNX3"]}
# cell-type classes, matched on ChIP-Atlas cell-type labels
# case-sensitive and anchored: a bare case-insensitive "T_cell" matched "lymphoblast_cells" and
# "trophoblast_cells" in the first run
PRIMARY_T = re.compile(r"(?<![A-Za-z])(CD4\+_T|CD8\+_T|T_cells?|T-cells?|T_lymphocytes?|Th1|Th2|Th17|"
                       r"Treg|Tconv|Thymocytes?)")
JURKAT = re.compile(r"Jurkat", re.I)
T_ALL = re.compile(r"CCRF-CEM|MOLT-4|CUTLL1|DND-41|Loucy|KOPT-K1|HPB-ALL|RPMI-8402|P12-Ichikawa|"
                   r"ALL-SIL|T-ALL|T_cell_acute", re.I)


def chip_header(antigen: str) -> list[str] | None:
    """First line of the ChIP-Atlas table via curl (this Python build has no CA bundle, and
    certificate checks are not switched off)."""
    res = subprocess.run(["curl", "-s", "-r", "0-524287", "-w", "\n%{http_code}",
                          CHIP_ATLAS.format(antigen)], capture_output=True, text=True, timeout=120)
    if res.returncode != 0:
        raise RuntimeError(f"curl failed for {antigen}: {res.stderr.strip()}")
    head, code = res.stdout.rsplit("\n", 1)
    if code == "404":
        return None
    if code not in ("200", "206"):
        raise RuntimeError(f"HTTP {code} for {antigen}")
    if "\n" not in head:
        raise RuntimeError(f"header for {antigen} longer than the range read")
    cols = head.split("\n", 1)[0].split("\t")
    if cols[0] != "Target_genes":
        raise RuntimeError(f"unexpected ChIP-Atlas header for {antigen}: {cols[:2]}")
    return cols[2:]                                   # drop Target_genes and <TF>|Average


def classify(cell: str) -> str:
    if JURKAT.search(cell):
        return "jurkat"
    if T_ALL.search(cell):
        return "t_all_line"
    if PRIMARY_T.search(cell):
        return "primary_t"
    return "other"


def main() -> None:
    lam = pd.read_csv(LAMBERT)
    tf = lam[lam["Is TF?"] == "Yes"]
    assert len(tf) == 1639, len(tf)
    tf_ensg = set(tf["Ensembl ID"])
    e = pd.read_csv(CENSUS, usecols=["regulator", "regulator_ensg", "is_self", "kind"])
    e = e[~e["is_self"]]
    reg = (e.groupby(["regulator", "regulator_ensg"])["kind"]
             .agg(n_rev=lambda k: int((k == "rev").sum()), n_stable=lambda k: int((k == "stable").sum()))
             .reset_index())
    reg["is_tf"] = reg["regulator_ensg"].isin(tf_ensg)
    reg["scored_via_partner"] = reg["regulator"].isin(PARTNERS)
    cand = reg[(reg["is_tf"] | reg["scored_via_partner"])
               & (reg["n_rev"] >= MIN_REV) & (reg["n_stable"] >= MIN_STABLE)].copy()

    rows = []
    for _, r in cand.sort_values("n_rev", ascending=False).iterrows():
        for antigen in PARTNERS.get(r["regulator"], [r["regulator"]]):
            cols = chip_header(antigen)
            counts = {"primary_t": 0, "jurkat": 0, "t_all_line": 0, "other": 0}
            cells = set()
            for c in cols or []:
                cell = c.split("|", 1)[1] if "|" in c else ""
                counts[classify(cell)] += 1
                if classify(cell) != "other":
                    cells.add(cell)
            rows.append({"regulator": r["regulator"], "antigen": antigen, "n_rev": r["n_rev"],
                         "n_stable": r["n_stable"], "chip_atlas_table": cols is not None,
                         "experiments_total": len(cols or []), **counts,
                         "t_cell_labels": "; ".join(sorted(cells))})
            print(f"  {r['regulator']:>8} via {antigen:<7} rev {r['n_rev']:>4} stable {r['n_stable']:>5}"
                  f"  ChIP total {len(cols or []):>4}  primary T {counts['primary_t']:>3}"
                  f"  Jurkat {counts['jurkat']:>3}  T-ALL {counts['t_all_line']:>3}")
    t = pd.DataFrame(rows)
    t.to_csv(OUT_TSV, sep="\t", index=False)
    by_reg = t.groupby("regulator").agg(primary_t=("primary_t", "sum"), jurkat=("jurkat", "sum"),
                                        t_all=("t_all_line", "sum"), any_table=("chip_atlas_table", "any"))
    out = {"_what": "mechanism step 4 preflight: direct-binding feasibility; no binding outcome computed",
           "tf_universe": "Lambert 2018 DatabaseExtract v1.01, Is TF? == Yes (1,639)",
           "lambert_sha256": hashlib.sha256(LAMBERT.read_bytes()).hexdigest(),
           "census_regulators": int(len(reg)), "census_tf_regulators": int(reg["is_tf"].sum()),
           "tf_regulators_with_any_reversal": int((reg["is_tf"] & (reg["n_rev"] > 0)).sum()),
           "eligibility": {"min_rev": MIN_REV, "min_stable": MIN_STABLE, "partners": PARTNERS},
           "eligible_regulators": int(cand["regulator"].nunique()),
           "eligible_reversal_edges": int(cand["n_rev"].sum()),
           "eligible_stable_edges": int(cand["n_stable"].sum()),
           "with_primary_t_chip": int((by_reg["primary_t"] > 0).sum()),
           "with_any_t_lineage_chip": int(((by_reg["primary_t"] + by_reg["jurkat"] + by_reg["t_all"]) > 0).sum()),
           "with_any_chip_table": int(by_reg["any_table"].sum()),
           "chip_atlas_url_pattern": CHIP_ATLAS}
    OUT.write_text(json.dumps(out, indent=1, default=int))
    print(json.dumps(out, indent=1, default=int))


if __name__ == "__main__":
    main()
