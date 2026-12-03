# Scripts

## What to run

Fifteen entry points. Each is self-documenting; read its header for the analysis
it performs, its inputs, and any cost warning.

```bash
./scripts/setup_after_clone.sh     # optional, marks the frozen Figure 4 bundle read-only

python scripts/census.py           # shared census, needed by Figures 1-4
python scripts/figure1.py          # Figure 1
python scripts/figure2.py          # Figure 2
python scripts/figure3.py          # Figure 3
python scripts/figure4.py          # Figure 4
python scripts/figureS1.py         # Supplementary Figure S1
python scripts/figureS2.py         # Supplementary Figure S2
python scripts/figureS3.py         # Supplementary Figure S3
python scripts/figureS5.py         # Supplementary Figure S5
python scripts/figureS6.py         # Supplementary Figure S6
python scripts/figureS7.py         # Supplementary Figure S7
python scripts/revision/fig_replication_support.py    # Supplementary Figure S8
python scripts/revision/fig_b8_alt_normalisation.py   # Supplementary Figure S9
python scripts/revision/fig_null_model_workflow.py    # Supplementary Figure S10
```

The analyses added in revision are in `revision/` (see its README for which of
them run from the committed data), the mechanism tests M22 to M24 behind
Supplementary Figure S6 are in `mechanism/`, and the comparison of state and
donor variation behind Supplementary Figure S7 is in `donor_stability/`.
`regulator_universe.py` and `figure_overlap_check.py` are helpers those scripts
import.

Supplementary Figure S4 (`figures/FigS4.pdf`) has a renderer, `figureS4.py`, but
it is not in the list above because it does not run from a clone. It fails closed
unless the enrichment run's checksum ledger is bound to a passing independent
audit of a full replay (`independent_audit_v2.json`), and that audit is written
by the cluster job in `hpc/enrichment_permutation_banks.sbatch`, not committed.
The run's outputs the renderer reads are committed under
`data/census/broad_alltarget_kegg_go_rank_enrichment_v2/production_v2/`.

`hpc/` documents the analyses that ran on a cluster. Their compact outputs are
committed, so the figure renderers do not require cluster access. Re-running
the M21 direct test requires the source-derived full-atlas per-cell total-UMI
table and `hpc/rna_content_normalisation.sbatch`; its 20,000-permutation
coherence test is also intentionally cluster-only.

## Everything else in this directory

The remaining files are the **renderer history**, and they are here because
they are what produced the published figures, not because they are meant to be
read.

Each figure was revised many times, and every revision was kept as a new file
that calls its predecessor and adjusts the result. Figure 3 reaches eight such
modules across roughly 8,300 lines; Figure 2 reaches ten. The entry points
above drive the final version of each chain.

Flattening those chains into one file per figure would mean re-deriving about
25,000 lines of layout logic, and any error would change a figure that is
already published. The chains are therefore kept intact and the entry points
give a clean interface over them.

Two consequences worth knowing if you modify anything here:

- Several renderers verify the SHA-256 of their dependencies, so editing or
  moving a chain file breaks the figure that pins it.
- Several refuse to overwrite an existing output directory. The entry points
  clear their own output first.
