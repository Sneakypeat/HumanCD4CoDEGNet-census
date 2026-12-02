# Frozen specification: donor-aware qualitative-interaction model

**Frozen:** 14 August 2026  
**Status:** specification only; no discovery fit or HPC job has been launched  
**Purpose:** go/no-go Analysis 1 in `REFRAME.md`  
**Primary question:** can activation-dependent opposite-sign perturbation effects be called with calibrated uncertainty and reproduce in donors and guides not used for discovery?

This document is binding for the first implementation. Changes after outcome inspection require a dated amendment and make the changed analysis exploratory.

## Verified source structure

- HPC project: `~/projects/codeg_atlas/`.
- Raw Rest/Stim48hr shards: eight guide-assigned H5AD files, four donors by two states, 1.13 TB total. The existing streamer has explicit controls for condition-correlated low-quality cells, multi-guide cells, missing-guide codes and shard-specific gene order.
- Donor-aware starting object: `data/GWCD4i.pseudobulk_merged.h5ad`, 278,684 pseudobulk rows by 18,129 genes. Its metadata include donor, state, 10x run, guide, perturbation, cell count, library total and pre-existing DE-quality flags. There are 984 non-targeting guides in the object.
- Guide design: 26,504 library records covering 12,654 target IDs; almost all targets have two guides.
- Existing state-decomposition sufficient statistics are not the input to this model. They were built for a different estimand and from an older 8 h subset.

## Frozen discovery universe

The universe is defined without using Stim48hr significance or reversal status.

1. Retain clean, single-guide targeting and non-targeting pseudobulks that pass the pre-existing atlas quality flags. Record each exclusion by reason.
2. A regulator enters if it has at least one retained targeting guide represented in every discovery donor/state cell needed for its contrast. Do not require 50 significant downstream targets or on-target significance; those are outcome-dependent legacy gates.
3. A target gene enters if it passes a single expression/testability rule learned from non-targeting controls only: CPM at least 1 in at least three of four donor-state NTC aggregates. Freeze the resulting target list before any perturbation coefficient is inspected.
4. The primary discovery partition is donors D1+D2. Donors D3+D4 are sealed until the model, shrinkage, probability threshold and practical-effect rule are frozen. The reciprocal D3+D4→D1+D2 analysis is a labelled sensitivity, not another independent test set.
5. Stable Ensembl IDs define regulator and target identity. Remove self effects where `regulator_ensg == target_ensg`, including symbol aliases such as QNG1→C9orf64.

The universe manifest must contain source hashes, every filter count, regulator and target lists, guide coverage by donor/state, and an explicit proof that no Stim48hr outcome column was used.

## Model and opposite-sign probability

Fit raw pseudobulk counts with a negative-binomial mean-variance model and library-size offset. The design within the discovery donors is

\[
\log \mu = \log(\mathrm{library\ size}) + \mathrm{donor} + \mathrm{state}
+ \mathrm{guide} + \mathrm{state}\!:\!\mathrm{guide},
\]

with guide coefficients subsequently combined to the regulator level by a pre-declared inverse-variance random-effects estimator. A guide is never selected or discarded using the sign of its effect. If exact guide-level fitting is computationally prohibitive, a regulator-level perturbation term may replace guide terms only after a simulation shows no material calibration loss.

For each regulator-target edge, derive the joint two-state contrast vector

\[
(\beta_R,\beta_S)=(\beta_\mathrm{Rest},\beta_\mathrm{Stim48})
\]

and its 2×2 covariance matrix. Estimate the posterior/empirical-Bayes probability in the two opposite quadrants,

\[
P_\mathrm{opp}=P(\beta_R>0,\beta_S<0)+P(\beta_R<0,\beta_S>0).
\]

The interaction coefficient alone is not a reversal. The primary call additionally requires both marginal local false-sign rates ≤0.10. Probabilities that both effects exceed |log2FC| 0.25 and 0.5 in opposite directions are reported as fixed sensitivities.

### Software gate

The login environment inspected on 14 August does not currently expose `edgeR`, `limma`, `DESeq2`, `glmmTMB`, `mashr` or `ashr`. Before production, create and lock a project environment; record package versions and lockfile. No ad hoc installation in a running analysis job is allowed. The reference implementation may use edgeR quasi-likelihood for joint contrasts plus a validated bivariate empirical-Bayes layer, or an equivalent negative-binomial implementation, but the choice must be frozen by the canary below—not by which gives more reversals.

## Calibration and threshold selection

Run a small canary first: 20 regulators spanning cell count and guide concordance, 1,000 target genes spanning expression, plus all NTC pseudo-perturbations.

Two null systems are mandatory:

1. **NTC pseudo-perturbations:** within donor × state × 10x run and matched cell-count decile, split non-targeting guides into pseudo-regulator groups matching the observed guide multiplicity.
2. **Perturbation-label null:** permute targeting-guide labels within donor × state × run × cell-count decile while preserving guide multiplicity and the fixed regulator-target testability mask.

Use at least 1,000 replicates for the full calibration. Select the smallest `P_opp` threshold in D1+D2 whose upper 95% Monte Carlo bound for empirical FDR is ≤0.10 under **both** nulls. If no threshold passes with at least 100 discoveries, the method is a main-paper no-go. Do not relax the FDR ceiling, expression filter, donor split or practical-effect threshold after seeing this result.

Mandatory calibration plots: predicted versus empirical FDR; null p/probability distribution; call rate by expression, cell count, guide agreement and regulator opportunity; and the two-dimensional Rest/Stim effect plane with simultaneous uncertainty.

## Locked comparators and validation

- **Legacy comparator:** padj <0.10 in both states plus opposite signs, evaluated on exactly the same pre-outcome universe.
- **Disjoint donors:** freeze on D1+D2, then score D3+D4 without refitting thresholds or shrinkage. Primary validation is direction-consistent opposite-sign recovery among edges testable in the held-out pair; report coverage and regulator-clustered uncertainty.
- **Disjoint guides:** guide 1 versus guide 2 is assigned from frozen library order/identifier, not observed effect quality. Discover in one guide set and score the other; swap only as sensitivity.
- **External data:** Arce is evaluated only for perturbation-target-state matches and is explicitly panel-selected. Replogle can test generic calibration but not activation-dependent reversal.

Primary comparisons are empirical FDR, number of discoveries, held-out precision/recovery with regulator-clustered 95% intervals, and calibration error. AUROC is not a discovery-method endpoint.

## Go/no-go decision

Analysis 1 passes only if all are true:

1. empirical FDR upper bound is ≤10% under both null systems;
2. held-out donor recovery exceeds its within-regulator matched null with regulator-clustered uncertainty excluding the null expectation;
3. guide-split direction is consistent and its coverage/precision are honestly reported;
4. calibration does not fail materially in any pre-specified expression, cell-count, guide-agreement or regulator-opportunity stratum; and
5. it adds calibrated yield, reproducibility or interpretable uncertainty beyond the legacy rule on the identical universe.

A failure is recorded as a no-go. It does not authorise changing the universe or presenting the largest-looking sensitivity as primary. Analysis 2 is not launched on post hoc edge calls after a no-go.

## Required outputs

- `analysis1_universe_manifest.json`
- `analysis1_edge_probabilities.parquet` (IDs, two effects, covariance, `P_opp`, false-sign rates, thresholds, testability flags)
- `analysis1_calibration.json` and null replicate summaries
- `analysis1_holdout_donors.json` and `analysis1_holdout_guides.json`
- `analysis1_legacy_comparison.json`
- environment lockfile, job scripts, stdout/stderr logs, input hashes, seed registry and one machine-readable `GO`/`NO_GO` decision record

No manuscript or main-figure claim may consume intermediate canary output.
