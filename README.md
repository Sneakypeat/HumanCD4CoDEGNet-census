# HumanCD4CoDEGNet — census

Sign-reversal census of trans-regulatory effects during human CD4+ T-cell activation.

A regulator can raise a target's expression in one cellular state and lower it in another. This repository holds the census that measures how often that happens genome-wide: of 83,489 regulator–target interactions significant in both the resting and 48 h stimulated states, 4,379 (5.2%) reverse sign.

## Data Availability
The released census is provided as a signed, directed graph in `data/census/census_master_edges.csv.gz`. It carries the per-state log2 fold change, standard error and adjusted p-value of every edge.

Supplementary Tables S1 to S11 are in [`docs/tables/`](docs/tables/). S8 Table is the machine-readable edge catalogue of all 83,489 edges, with its columns defined in `S8_Table_columns.csv`; S9 Table lists the housekeeping genes of the alternative normalisation; S10 Table gives donor-specific effects for the S3 Table edges; S11 Table gives regulator enrichment and target convergence in stricter subsets. S4 Table gives, for each of the 4,379 reversals, whether both guides could be evaluated and agree in sign and whether the donor- and guide-aware mixed model gives interaction support, that is, a significant interaction in the reversal's direction. Interaction support does not require the model's fitted endpoints to have opposite signs, so `mixed_model_fitted_endpoints_opposite` records their sign agreement separately. `in_532_subset` and `in_100_subset` flag the two high-magnitude subsets (weaker endpoint above an absolute log2 fold change of 0.5 and 1.0); the 100 are contained in the 532. The table is built from `data/revision/high_magnitude_support_edges.csv.gz` and `data/revision/interaction_mixed_model_edges.csv.gz`.

The Supplementary Notes of the second revision (Notes 1 to 7) are in
[`docs/Supplementary_Notes_R2.pdf`](docs/Supplementary_Notes_R2.pdf) (also as
[`.docx`](docs/Supplementary_Notes_R2.docx)). The first-revision Notes (1 to 5) are kept in
[`docs/Supplementary_Notes_R1.pdf`](docs/Supplementary_Notes_R1.pdf).

The extended methods are provided in
[`docs/Extended_Protocol_M1-M21.pdf`](docs/Extended_Protocol_M1-M21.pdf), and the
extended results in [`docs/Extended_Analysis_R1-R7.pdf`](docs/Extended_Analysis_R1-R7.pdf).
The compact outputs for the full-atlas RNA-content normalisation audit are
`data/census/rna_content_umi_shift_full_atlas.json`,
`data/census/rna_content_per_regulator.tsv` and
`data/census/rna_content_confound.json`. The underlying 14.85-million-cell
total-UMI table is derived from the source atlas and is not redistributed here;
[`scripts/analysis/rna_content_full_atlas.py`](scripts/analysis/rna_content_full_atlas.py)
accepts that table explicitly via `--percell`.
The post-hoc status, estimand and claim boundary are preserved in the
[`RNA-content confound record`](docs/RNA_CONTENT_CONFOUND_2026-09-11.md).

*   **Source atlas:** genome-scale CRISPRi Perturb-seq of primary human CD4+ T cells,
    Zhu et al., *Cell* (2026), [doi:10.1016/j.cell.2026.08.002](https://doi.org/10.1016/j.cell.2026.08.002).
    The processed differential-expression statistics this work reads are distributed
    through the Virtual Cells Platform; the 39 GB atlas is not redistributed here.
*   **Third-party annotations:** not redistributed. The frozen tables derived from them
    are committed under `data/fig3c_fixed_annotation_stack_v4/source_reference/`, and
    that directory's `go_slim_source_manifest.json` records the release and checksum of
    each download. The releases used were:
    *   GO ontology `go-basic.obo`, release 2026-07-26, from [current.geneontology.org/ontology/go-basic.obo](https://current.geneontology.org/ontology/go-basic.obo)
    *   GO eukaryotic cellular-process ribbon slim, same release
    *   UniProt human GOA annotations `goa_human.gaf`, GAF 2.2, generated 2026-07-28, from [current.geneontology.org/annotations/goa_human.gaf.gz](https://current.geneontology.org/annotations/goa_human.gaf.gz)
    *   UniProt human `goa_human.gpi`, GPI 2.0, generated 2026-07-28
    *   Reactome pathways GMT, v97, from [reactome.org/download-data](https://reactome.org/download-data)

## Prior work

The co-differential-expression approach this census builds on was developed in yeast:

> Nasar MI, Rehman SSU, Ott S, Alam MT. Uncovering coordinated pathway interactions
> through gene co-differential expression in yeast. *Nucleic Acids Research* 54(1),
> gkaf1410 (2026). [doi:10.1093/nar/gkaf1410](https://doi.org/10.1093/nar/gkaf1410)

## Reproducing the Results

**Environment Setup:**
Install the required dependencies using the provided `requirements.txt`:
```bash
pip install -r requirements.txt
```

**Run Figures:**
Execute the polished figure scripts to reproduce the manuscript's figures:
```bash
python scripts/census.py
python scripts/figure1.py
python scripts/figure2.py
python scripts/figure3.py
python scripts/figure4.py
python scripts/figureS1.py
python scripts/figureS2.py
python scripts/figureS3.py
python scripts/figureS5.py
python scripts/figureS6.py
python scripts/figureS7.py
python scripts/revision/fig_replication_support.py    # Supplementary Figure S8
python scripts/revision/fig_b8_alt_normalisation.py   # Supplementary Figure S9
python scripts/revision/fig_null_model_workflow.py    # Supplementary Figure S10
```

**Revision analyses:** the analyses added during peer review are in
[`scripts/revision/`](scripts/revision/), with their outputs in `data/revision/`. Its
[README](scripts/revision/README.md) lists each script and whether it runs from the
committed data or needs the source atlas or a cluster. The mechanism tests M22 to M24
(Supplementary Figure S6) are in `scripts/mechanism/` and the comparison of state and donor
variation in regulator maps (Supplementary Figure S7) is in `scripts/donor_stability/`, with
outputs in `data/mechanism/` and `data/donor_stability/`.

Supplementary Figure S4 is rendered by [`scripts/figureS4.py`](scripts/figureS4.py)
from the network-adjusted enrichment run in
`data/census/broad_alltarget_kegg_go_rank_enrichment_v2/production_v2`. Every file of
that run is committed except the two permutation null banks, which are 198 MB each and
are regenerated with their checksum ledger by
[`scripts/hpc/enrichment_permutation_banks.sbatch`](scripts/hpc/enrichment_permutation_banks.sbatch).
The renderer fails closed unless the run's checksum ledger is bound to a passing independent
audit (`independent_audit_v2.json`), which the same cluster job writes and which is not
committed, so it renders only from a completed cluster run: point it at that run's analysis
directory with `CODEG_ENRICHMENT_DIR`. The published figure is `figures/FigS4.pdf`. The cluster command for
the full-atlas audit and its 20,000-permutation coherence test is documented in
`scripts/hpc/rna_content_normalisation.sbatch`.

## Design records

Dated design specifications are committed under [`docs/prereg/`](docs/prereg/). We call an
analysis internally prespecified when its universe, statistic and decision rule were written
in a dated specification before the statistic was computed. These specifications were kept
with the analysis record and were not deposited in a public registry beforehand, so they
document the order of work but do not amount to registration. Supplementary Note 4 of the
paper lists which analyses are internally prespecified and which are exploratory; every
analysis added in revision is exploratory.

| Record | Analysis | Status in the paper |
|---|---|---|
| `PRESPEC_module_cotarget_structure.md` | Co-target structure among reversal-bearing regulators | internally prespecified |
| `GSE140244_TARGET_GATING_FROZEN_SPEC_2026-08-14.md` | Target activation trajectories in GSE140244 | internally prespecified |
| `PRESPEC_mechanism_M22_M24.md` (+ `.sha256`) | Mechanism tests M22 to M24, primary statistics | internally prespecified |
| `SONG_GSE249595_EXTERNAL_VALIDATION_FROZEN_DESIGN_2026-09-01.md` | Song GSE249595 Jurkat comparison | internally prespecified; reported descriptively, as the specification requires when fewer than ten regulators are measurable |
| `PRESPEC_gsea_reversal_burden.md` | Network-adjusted KEGG and GO rank enrichment | specified before running; exploratory after a post hoc method correction |
| `SIGNED_KEGG_TRANSITION_MAP_EXPLORATORY_DESIGN_2026-08-25.md` | Signed KEGG overlap | exploratory design |
| `PREREG_QUALITATIVE_INTERACTION_MODEL_2026-08-14.md` | Donor-aware interaction model | stopped before it was fitted; the mixed model reported in the paper is a different, exploratory model |
| `PRESPEC_mechanism_step1_regulator_side.md` (+ `.sha256`) | Regulator-side closure, step 1 of the mechanism plan | specification for `scripts/mechanism/regulator_side_closure.py` |

The specifications for the cell-cycle axis test, the orientation-versus-function matching
and the pathway-coherence test are also in `docs/prereg/`. The `.sha256` files are the seals
that the mechanism scripts check before they run. The extended protocol (M1-M21) and
extended results (R1-R7) are in [`docs/`](docs/).

## Compute

The permutation, bootstrap and resampling analyses behind the census ran on the
UAEU HPC cluster under Slurm. Their outputs are committed, so the figure scripts
here run on a laptop.

## Networks

The networks are deposited in NDEx: the full trans-regulatory census
([9c91cf3e-ac18-11f1-a428-005056ae3c32](https://www.ndexbio.org/viewer/networks/9c91cf3e-ac18-11f1-a428-005056ae3c32))
and the sign-reversal subnetwork
([9982abce-9586-11f1-bdc8-005056ae3c32](https://www.ndexbio.org/viewer/networks/9982abce-9586-11f1-bdc8-005056ae3c32)).

## Licence

Released under the MIT Licence. See [LICENSE](LICENSE) for the full text.
