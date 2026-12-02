# Song GSE249595 external validation: frozen outcome-blind design

> **Historical v1 record, not the operative contract.** Do not implement this file alone. The canonical v1.1 amendment replaces the v1 cell-quality rule, hash workflow, guide-correction family and overlap binding. The active contract and verification instructions are in `results_data/external_validation/song_gse249595_analysis_freeze/README.md`.

**Frozen:** 1 September 2026, before opening any Song transcriptome, guide-count or hash-count matrix values.

## Decision

Song GSE249595 can test one bounded question: are CoDEG census reversal edges more likely than sign-stable edges from the same regulator to change coefficient sign between untreated and 24 h activated Jurkat cells?

This is an independent-laboratory, T-lineage sensitivity analysis. It is not primary-CD4 replication, a 48 h replication or evidence of direct regulator-to-target control.

## Frozen inputs and identity boundary

The only Song information used to define the analysis before outcomes is:

1. Song et al., *Nature Cell Biology* 2025, DOI `10.1038/s41556-025-01626-9`;
2. the GSE249595 GEO metadata and deposited feature definitions;
3. Supplementary Table 1, the published perturbation-library gene list;
4. Supplementary Table 2, the 374-gene targeted readout panel;
5. the pre-existing trans-edge census in `results_data/census/census_master_edges.csv.gz`.

The primary overlap is the pinned Entrez-to-HGNC-to-Ensembl identity join produced by `scripts/freeze_song_gse249595_panel_overlap.py`. It permits only a unique Song Entrez ID to approved HGNC symbol and canonical Ensembl ID mapping. It does not use unconstrained synonyms. The literal symbol join is retained as a sensitivity. Perturbation availability must also be confirmed against the deposited 83,401-guide feature reference. Any Supplementary Table 1 versus guide-reference discrepancy is reported and cannot be resolved by inspecting expression outcomes.

Only census trans edges are eligible. A reversal edge has `kind=reversal`. A stable comparator has `kind=stable`, belongs to a regulator with at least one eligible reversal and has a target in the same 374-gene Song panel. Stable means same sign at the two census endpoints, not unchanged magnitude.

The overlap manifest and all input hashes must exist before the first count matrix is read. The expected pre-outcome overlap from the audited identity join is approximately 360 reversals across 132 regulators with 2,057 same-regulator stable comparators. Exact counts are authoritative only after the overlap manifest binds the supplement, HGNC snapshot, guide reference and census hashes.

## Reconstruction of the deposited cells

The GEO deposit contains unfiltered STARsolo matrices over the full barcode whitelist, not the authors' final object. The following rules are therefore fixed before reconstruction.

### Cell calling and RNA quality control

> **Superseded by v1.1.** In particular, the five-MAD exclusions below are not part of the primary reconstruction.

Work channel by channel for all 16 channels.

1. Sum transcript UMIs per barcode over the deposited transcriptome features.
2. Rank barcodes by total transcript UMI. Let `u99` be the 99th percentile among the 60,000 largest totals, matching the authors' expected recovery per channel. Retain barcodes with total UMI at least `0.1 * u99`.
3. Require at least 10 detected transcript features.
4. Within channel, exclude cells whose `log1p(total transcript UMI)` lies more than five median absolute deviations from the median. Exclude cells whose mitochondrial UMI fraction exceeds the channel median by more than five median absolute deviations. If a required MAD is zero or undefined, stop rather than substitute a threshold.

These fixed robust outlier rules replace the unpublished mitochondrial and mRNA cut-offs. They may not be tuned to reproduce the reported cell count.

### Hash demultiplexing and state

> **Superseded by v1.1.** Use the pinned deMULTIplex workflow in the canonical amendment.

Run `deMULTIplex::classifyCells` separately in each channel using its documented defaults and a lockfile-pinned package version. Retain only cells assigned to exactly one of the seven known hashes. Map `untreated_1` to untreated and the six `activated*_1` labels to activated. The six activated hashes are technical labels, not biological replicates. Include them as fixed effects; do not use them as independent samples.

### Guide calling

> **Superseded by v1.1.** The per-cell correction family below is effect-only sensitivity; the primary correction family is per channel as defined in v1.1.

Call guides separately by channel after cell and hash filtering.

For guide `g`, estimate its background frequency from its total guide UMIs divided by all guide UMIs in that channel. For cell `i`, let `n_i` be total guide UMIs and `x_ig` the UMI count for guide `g`. Use the upper-tail binomial probability

`P[X >= x_ig | X ~ Binomial(n_i, p_g)]`.

Apply Benjamini-Hochberg correction within each cell across all 83,401 guide hypotheses, assigning `p=1` to zero-count guides. Call a guide at `q <= 0.05`. A cell carries perturbation gene `r` when at least one called guide maps to `r`; multiple guides to the same gene remain a binary gene-level exposure in the primary model. This correction family is fixed and may not be changed to force the reported median of 13 guides per cell.

## Primary coefficient model

Do not use guide-positive versus guide-negative pseudobulk. The median cell carries many perturbations, so all adequately represented perturbations must be fitted jointly.

For each of the 374 targets, define target-excluded log-normalised expression

`y_it = log1p(10000 * count_it / max(1, sum_{j != t} count_ij))`.

Fit untreated and activated cells separately:

`Y_s = C_s Gamma_s + D_s B_s + E_s`.

Here:

- `Y_s` is the cell by 374 target-expression matrix;
- `D_s` is the binary cell by perturbation-gene matrix;
- `C_s` contains an intercept, channel fixed effects, activated-hash fixed effects in the activated model, standardised `log1p` transcript UMI, detected-feature count, mitochondrial fraction, total guide UMI, total called-guide count and total hash UMI;
- `B_s` contains state-specific perturbation coefficients.

Estimate `B_s` by ridge regression after leaving `C_s` unpenalised:

`argmin ||Y_s - C_s Gamma_s - D_s B_s||_F^2 + 0.01 ||B_s||_F^2`.

Use binary, unscaled perturbation columns and float64 sparse linear algebra with a relative solver tolerance of `1e-8`. The ridge penalty is fixed at `lambda=0.01`, matching the authors' scMAGeCK-LR default. It is not selected by cross-validation. Include every perturbation gene carried by at least 10 cells in that state and present in at least two channels. Rarer perturbations contribute only through called-guide burden and are not individually estimated.

The primary coefficients are average high-MOI perturbation effects on the targeted log-expression scale. They are not log2 fold changes and their magnitudes are not compared with the primary-CD4 census coefficients. X-Cell predictions and perturbation-response scores are not substitutes for these measured coefficients and are outside this analysis.

## Count-based eligibility and feasibility gates

All gates are evaluated exactly once. Failure stops confirmatory analysis. Thresholds are not relaxed after looking at edge signs.

### Dataset reconstruction gate

Require all of the following:

- 16 channels pass byte and sparse-matrix schema checks;
- 400,000 to 800,000 retained hash-singlet cells in total;
- at least 30,000 untreated and 300,000 activated cells;
- untreated cells comprise 5% to 20% of retained cells;
- both states occur in every channel;
- the median called guides per cell is 8 to 18;
- the mean number of carrier cells per perturbation gene is 200 to 800.

Values outside these broad ranges indicate that the authors' object was not reproduced. Stop and seek author metadata rather than retuning filters.

### Focal-regulator coverage gate

A regulator enters the primary coefficient comparison only if it has:

- at least 25 guide-positive untreated cells and 100 guide-positive activated cells;
- carriers in at least four untreated channels and eight activated channels;
- at least two physical guides, each observed in at least five untreated and 20 activated cells;
- at least two eligible reversal edges and two eligible stable comparators.

The primary test proceeds only with at least 30 regulators, 150 reversal edges, 300 stable comparators and 20 regulators with a non-tied paired difference.

### Manipulation gate

Use self-transcript effects only as a dataset-level manipulation check. If at least ten primary regulators have their own transcript in the 374-gene panel, require at least 70% to have a negative on-target coefficient in both states. Do not remove individual regulators according to their observed self-effect in the primary analysis. If fewer than ten are measurable, label the manipulation gate unevaluable and stop confirmatory inference.

### Precision gate

Refit the frozen model after leaving out each of the 16 channels in turn. A coefficient endpoint is leave-one-channel stable when at least 14 of 16 refits retain the full-fit sign. Require at least 50 eligible reversal edges across at least 20 regulators to be stable at both endpoints. This is a dataset-level feasibility gate only. The primary analysis still uses every count-eligible edge, so precision is not used to select favourable edge outcomes.

### Numerical gate

Require solver convergence at the frozen tolerance, finite coefficients for every eligible edge and identical results from a repeated run with the same inputs and thread limits. A failed fit is retained and reported. It is not retried with a different penalty.

## Primary estimand and test

For eligible edge `e`, define

`F_e = 1[sign(beta_untreated,e) != sign(beta_activated,e)]`.

No edge-level significance or FDR threshold is applied. This avoids turning lower precision in the 10% untreated arm into a selection rule.

For each eligible regulator `r`, calculate

`Delta_r = mean(F_e for census reversals of r) - mean(F_e for stable comparators of r)`.

The primary estimand is the unweighted median of `Delta_r` across regulators. The primary null is that positive and negative regulator differences are equally likely. Test it with a two-sided exact binomial sign test over non-zero `Delta_r`; report ties, the median difference and a 95% percentile interval from 50,000 regulator-cluster bootstrap draws with seed `20260901`. Regulators, not edges or cells, are the inferential units.

Also report, without an inferential p value, the pooled reversal and stable flip proportions and the Mantel-Haenszel common odds ratio stratified by regulator. These descriptive quantities maintain comparability with the Arce analysis but do not replace the regulator-level test.

## Secondary analyses and multiplicity

Three secondary regulator-level tests are fixed:

1. **Direction match:** both Song signs equal the corresponding census Rest and Stim48 signs.
2. **High-magnitude core:** census reversals with absolute coefficient above 0.5 at both endpoints, compared with the same stable pool.
3. **Precision-resolved subset:** edges with leave-one-channel-stable signs at both Song endpoints.

Each uses the same paired regulator difference and two-sided sign test. Apply Benjamini-Hochberg correction across exactly these three secondary p values and use `q < 0.10`. They cannot rescue a failed primary test.

The following are robustness checks with effect estimates only: literal-symbol overlap, ridge penalties `0.1` and `1.0`, count-coded rather than binary within-gene guide exposure, odd-versus-even physical-guide partitions and a same-regulator stable subset matched without replacement on the census weaker-endpoint magnitude and geometric mean target abundance. No robustness check generates a confirmatory p value.

Loss-versus-gain, named regulators, named targets and pathways are exploratory. They may be displayed only with every eligible member shown and cannot support a new inferential claim.

## Interpretation rule

Support requires all gates to pass, a positive primary median difference and a primary two-sided `p < 0.05`. The permitted statement is:

> In an independent-laboratory high-MOI Jurkat CRISPRi screen, census reversal edges changed coefficient sign between untreated and 24 h activated cells more often than sign-stable edges from the same regulators.

Do not call this genome-wide replication. The assay uses one Jurkat line, a 24 h endpoint, a targeted 374-gene readout, unequal state sampling and technical channels rather than independent donors. It does not establish sign orientation unless the direction-match secondary passes, and it never establishes direct binding, mediation or molecular mechanism.

If the primary result is null or negative after all gates pass, report no detectable enrichment under this external assay. If a feasibility gate fails, report that Song was not informative for the frozen test. Neither outcome may be reopened by changing filtering, guide calling, penalties, coverage thresholds, endpoints or comparison sets.

## Required retained outputs

Retain and hash:

- acquisition and schema manifests;
- overlap and identity manifests;
- per-channel cell, hash and guide-calling QC tables;
- the exact cell and guide inclusion masks;
- the model design manifest and software lockfile;
- all eligible state-specific coefficients;
- leave-one-channel coefficient summaries;
- regulator-level primary and secondary tables;
- the complete test report, including failed gates and null results.

After count access begins, any code defect requires a versioned amendment that names the defect and retains the invalidated run. Scientific thresholds or estimands cannot be amended from observed results.
