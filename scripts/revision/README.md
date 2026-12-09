# Revision analyses

Analyses added during peer review of the manuscript (CSBJ, first and second revisions). Every one is
exploratory (Supplementary Note 4). Outputs are committed under `data/revision/`, so the
figures and tables that use them do not need the source atlas or a cluster.

Each script's header states its inputs, outputs and the question it answers. The column
**Runs from this repository** says whether every input is committed here:

- **yes**: run it from the repository root, e.g. `python scripts/revision/interaction_contrast_census.py`.
  Each script marked yes was rerun from a fresh copy of this repository and reproduced the
  committed outputs: the same JSON values and table cells, and for figures the same text and
  rendering.
- **source**: also needs the differential-expression files of the source atlas
  (`GWCD4i.DE_stats.h5ad`, `GWCD4i.DE_stats.by_donors.h5mu` or `GWCD4i.DE_stats.by_guide.h5mu`
  from the Virtual Cells Platform), placed in `data/`.
- **cluster**: reads the raw atlas shards or cluster work files; the matching `.sbatch` file
  records the job.

## Noise and the reversal count (Supplementary Note 1, S5 Table)

| Script | What it does | Runs from this repository |
|---|---|---|
| `interaction_contrast_census.py` | Test of the difference between the two endpoints for every census edge | yes |
| `prevalence_interval_and_delta_sweep.py` | Regulator-clustered interval on the reversal rate; sweeps of the significance threshold and the minimum endpoint difference | yes |
| `null_proportion_census.py` | Storey null proportions of each state's tests | source |
| `donor_pair_noise_floor.py` | Opposite signs between disjoint donor pairs, within one state against across states, from the atlas's by-donor statistics. Shows excess disagreement across states; not a bound on false reversals | source |
| `deposited_lfc_shrinkage_check.py` | Whether the deposited log2 fold changes are shrunk | source |
| `ntc_sham_null.py`, `ntc_smoke.sbatch` | Sham regulators built from non-targeting cells. Only a smoke run was made, with 200 random regulators in the real arm: `data/revision/ntc_sham_null_SMOKE.json` | cluster |

## Support for individual reversals (Figure 1h, Supplementary Figure S8, S4 and S6 Tables)

| Script | What it does | Runs from this repository |
|---|---|---|
| `holdout_attrition.py` | Donor-pair holdout from discovery to recurrence, with matched stable edges | source |
| `holdout_mixture_bound.py` | Upper bounds on the share of donor-pair reversal calls that do not recur like their matched stable edges, from the holdout's matched pairs | yes |
| `guide_level_extract.py`, `.sbatch` | Per-guide statistics for the census regulators (250 MB output, not committed) | source |
| `guide_level_holdout.py` | Sign agreement between the two guides of each regulator, against stable edges matched within 0.25 SD of magnitude and standard error: `data/revision/guide_level_holdout_sdcaliper.json`, the result reported. `--legacy-unstandardised-caliper` reproduces the first-round files, `data/revision/guide_level_holdout.json` and its edge table, which matched within 0.25 natural-log units | source (needs the extract above) |
| `interaction_mixed_model_extract.py`, `.sbatch` | Pseudobulks for the donor- and guide-aware mixed model, committed in `data/revision/interaction_mm/` | cluster |
| `interaction_mixed_model_fit.R` | Per-edge negative-binomial mixed model, fitted to those pseudobulks | reads committed pseudobulks |
| `interaction_mixed_model_verify.py` | Recounts the mixed-model result independently of the R script | yes |
| `high_magnitude_support_flags.py` | Per-reversal guide and mixed-model support; source of S4 Table | yes |
| `arce_matched_recurrence.py` | Recurrence in Arce et al. against stable edges matched on magnitude and precision | yes |
| `fig_replication_support.py` | Supplementary Figure S8 | yes |

## Regulators

| Script | What it does | Runs from this repository |
|---|---|---|
| `target_aware_regulator_null.py` | Regulator enrichment against a null that accounts for each target's own tendency to reverse; source of S7 Table | yes |
| `regulator_knockdown_covariates.py` | Reversal probability against knockdown strength, guide efficiency and the regulator's baseline expression | source |

## Activation, normalisation and covariates (Supplementary Note 3, Supplementary Figure S9)

| Script | What it does | Runs from this repository |
|---|---|---|
| `activation_blunting.py`, `.sbatch` | Whether reversals arise from knockdowns that blunt activation | cluster |
| `ntc_induction.py`, `.sbatch` | Per-target activation induction in the atlas's non-targeting cells | cluster |
| `activation_orientation.py` | Whether activation blunting can produce the alignment of orientation with target induction | yes |
| `activation_panel_overlap.py` | Construction of the activation panel and its overlap with the census, from the committed panel and gate files | yes |
| `activation_panel_rerun.sbatch` | The cluster job that rebuilt the panel | cluster |
| `alt_normalisation.py`, `.sbatch` | Reversals under two further normalisations | cluster |
| `alt_normalisation_raw_decomposition.py` | Decomposition of the raw-count arm of that comparison | yes |
| `fig_b8_alt_normalisation.py` | Supplementary Figure S9 | yes |
| `atlas_cellcycle_viability.py`, `.sbatch` | Per-cell cell-cycle scores, cell recovery and control-cell detection across the raw atlas | cluster |
| `proliferation_viability.py` | Reversal burden against each knockdown's effect on proliferation and viability | yes |
| `reversal_covariates_b3.py` | Reversal rate against target baseline expression, sequencing depth and cell-cycle state. With `--clustered`, standard errors clustered by regulator and a cluster bootstrap: `data/revision/reversal_covariates_b3_clustered.json` | inputs committed; needs more than 6 GiB of memory, not rerun here |
| `verify_raw_atlas.py`, `atlas_var_gene_names.py` | Checks on the restored raw atlas, and its gene table | cluster |

## Targets, decomposition and degree distributions (Supplementary Note 2)

| Script | What it does | Runs from this repository |
|---|---|---|
| `target_adjusted_coherence.py` | Target-level directional coherence after adjustment for target properties | yes |
| `orientation_asymmetry_regulator_level.py` | Orientation asymmetry of the high-magnitude reversals at the regulator level | yes |
| `decomposition_attrition.py`, `decomposition_calibration.py` | Attrition and matched technical envelopes for the single-cell decomposition. They import the frozen Figure 4 response-shape builder, which is not in this repository; they are kept as the record of the computation. With `--clustered`, `decomposition_calibration.py` adds a joint cluster bootstrap over regulators: `data/revision/decomposition_calibration_clustered.json` | no |
| `composition_both_endpoints.py`, `.sbatch` | Whether composition along the fitted activation axis could set the sign at either endpoint of each reversal, against matched stable edges and randomly assigned activation levels (Supplementary Note 5) | `analyse` step: yes; `extract` step: cluster |
| `truncated_powerlaw_lrt.py` | Pure against exponentially truncated power law on the degree tails | yes, with one difference. The committed file was written with fewer replicates than the script's defaults: `--families regulator --boot 1000 --e2e 200`, then `--families target --boot 500 --e2e 0` and `--families reversal --boot 500 --e2e 0`. Rerun from a fresh copy with those settings (several hours per family, on a cluster), every bootstrap count, p-value and likelihood ratio is identical. The fitted cutoff parameters of the reversal family agree to 9 × 10⁻⁹ relative, which is the optimizer's precision but outside the 10⁻⁹ tolerance used for the other scripts |

## Second revision (Supplementary Notes 6 and 7, S10 and S11 Tables)

| Script | What it does | Runs from this repository |
|---|---|---|
| `conjunction_reversal_test.py` | Conjunction (intersection-union) test for opposite true signs at the two endpoints, over the 4,779,629 pairs of census regulators and census targets with deposited statistics in both states. Known-truth simulations of the same procedure run first, and the script stops before reading real data if any of them fails (Supplementary Note 6). The design record named in its header is not part of this repository | source |
| `conjunction_reversal_posthoc_describe.py` | Weaker-endpoint z of the reversals and of the stable edges against the threshold the conjunction test required; descriptive | yes |
| `r2_arce_exact_orientation.py` | Share of reversals whose two Arce et al. endpoint signs equal the atlas signs, against matched stable edges, with a regulator-cluster bootstrap. Reuses `arce_matched_recurrence.py` and first reproduces its stored result | yes |
| `r2_donor_specific_effects.py` | Donor-specific knockdown effects at rest and 48 h for every mixed-model edge, and for the S3 Table panel (S10 Table) | yes (reads the committed pseudobulks) |
| `r2_stringent_subset_enrichment.py` | CCNC and SAGA enrichment and target-level directional convergence in stricter subsets, with both nulls refitted on each subset (Supplementary Note 7, S11 Table) | yes |
| `r2_facts.py` | Counts quoted in the second revision: unique edges of the donor-pair holdout, mixed-model diagnostics, the CBFB–IL2RA values and the housekeeping-gene pool | yes |
| `r2_t3_reference_endpoints.py` | The t3 reference of the mixed-model sensitivity analysis applied to the endpoint effects of the same fits: the \|z\| a single edge needs to pass, and the matched stable edges whose endpoint effects stay significant (response letter, Major comment 2) | yes |
| `r2_activation_level_cells.py` | Knockdown and control cells in each activation level | yes (reads the committed copy of the cluster table of the state decomposition, `data/revision/cluster/atlas_decomposition_units.csv.gz`) |

## Other

- `fig_null_model_workflow.py`: Supplementary Figure S10, the null and reference models of the study.
- `test_*.py`: positive and negative controls for the cluster analyses, on synthetic data written
  in the atlas's own file layout. `test_guide_caliper.py` runs from this repository;
  `test_composition_both_endpoints.py` and `test_clustered_uncertainty.py` import the atlas
  decomposition and Figure 4 builders, which are not in this repository.

The mechanism tests M22 to M24 (Supplementary Figure S6, `scripts/figureS6.py`) are in
`scripts/mechanism/`, and the comparison of state and donor variation in regulator maps
(Supplementary Figure S7, `scripts/figureS7.py`) is in `scripts/donor_stability/`. Their
outputs are in `data/mechanism/` and `data/donor_stability/`. GEO GSE140244 and the guide
knockdown table of the source atlas are third-party files and are not redistributed.
