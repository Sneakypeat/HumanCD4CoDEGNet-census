# Frozen independent validation of target-state gating in GSE140244

**Frozen:** 2026-08-14, before any target-universe join or target-linked outcome
inspection. The raw count file had already been staged, and an independent generic
structural audit had streamed all 57,820 rows and all count cells to validate row widths,
integer/nonnegative values, gene identifiers and sample-header alignment. No frozen
target identity, direction group, target-universe join or grouped target result was
opened. The design is therefore outcome-blind for this target hypothesis, but it is not
an absolute pre-expression-file-access seal.

## Biological question

Do targets whose repeated CRISPRi effects reverse in one common direction also move in
the corresponding direction during unperturbed T-cell activation?

The directional prediction is fixed from the CD4 CRISPRi atlas:

- a unanimous positive-to-negative knock-down effect (`lost_on_activation`) predicts
  that the target is induced from 0 to 48 h, because activation recruits net positive
  dependence on the perturbed regulators;
- a unanimous negative-to-positive effect (`gained_on_activation`) predicts that the
  target is repressed from 0 to 48 h, because activation recruits net negative
  dependence on the perturbed regulators.

This is a target-state association. It does not show that the target chooses its
regulators, that any edge is direct, or which molecular interaction changes.

## Frozen target universe

The universe contains every stable-Ensembl-ID trans target with at least two catalogue
reversal edges whose Rest signs are unanimous. A spare non-reversing edge is not needed
for this independent test. The census alone determines eligibility and direction.

- Primary: at least 2 reversal edges.
- Sensitivity 1: at least 3 reversal edges.
- Sensitivity 2: at least 5 reversal edges.
- Version suffixes in GSE140244 will be removed. Duplicate rows resolving to one
  versionless Ensembl ID will be summed. No gene-symbol fallback is allowed.
- A frozen target absent from GENCODE v19 is `UNMAPPED`, not zero expressed.
- No target can be excluded using its 48 h value.

The target table and its SHA-256 seal are produced by
`scripts/freeze_gse140244_target_gating.py`.

## Independent cohort and inferential unit

GSE140244 contains memory CD4+ T cells from 24 healthy donors stimulated with
anti-CD3/CD28 beads at 0, 2, 4, 8, 12, 24, 48 and 72 h. Official metadata contain 22
donors with both 0 and 48 h samples. Samples from a donor remain on one RNA-seq plate,
so the paired within-donor contrast also blocks plate. If a donor has A/B repeat time
courses, raw counts are summed within donor and time before normalisation. The donor,
not the target or target-regulator edge, is the primary inferential unit.

## Frozen processing

1. Verify the staged official raw gene-count matrix filename and checksum.
2. Require every count-matrix sample column to map uniquely to the official metadata.
3. Sum repeat columns within donor and time.
4. Drop only genes with zero counts in every pseudobulk. Estimate TMM library factors
   across all donor-time pseudobulks and calculate log2 CPM with prior count 0.5.
5. For each target and paired donor, compute `delta = logCPM_48h - logCPM_0h`.
6. Keep all mapped primary-universe targets in the main analysis. A 0 h expression
   floor is allowed only as a labelled sensitivity; it cannot replace the primary.

The submitted normalised matrix may be used only as a pre-declared normalisation
sensitivity. It cannot determine which result is primary.

## Primary donor-level test

For each paired donor, calculate the rank-separation statistic

`AUC_d = P(delta_lost > delta_gained) + 0.5 P(tie)`.

This is the Mann-Whitney probability comparing target changes in the two frozen
direction groups, but its within-donor target-level p-value is never used. The primary
effect is the median `AUC_d - 0.5` across donors. The sole confirmatory p-value is an
exact one-sided sign test of the number of donors with `AUC_d > 0.5`; exact ties are
discarded. Success requires the prespecified positive direction and `p <= 0.05`.

Report, regardless of result:

- mapped targets in each direction;
- all 22 donor AUC values;
- median AUC and interquartile range;
- number of positive, negative and tied donors;
- exact sign-test p-value;
- per donor, the median target delta in each direction group and their difference.

## Frozen nuisance checks

Direction-group imbalance is already neutralised by the probability/AUC statistic.
The principal stratified sensitivity conditions target comparisons on:

- quartile of pooled 0 h logCPM, defined without 48 h values;
- the already frozen census in-degree quartile;
- reversal-count category 2, 3-4 or 5+.

Within each combined stratum containing both directions, calculate concordant
lost-versus-gained target pairs; pool pair numerators and denominators to obtain one
stratified AUC per donor. Apply the same exact donor sign test. Also report the primary
test separately for targets with at least 3 and at least 5 reversals. These are
sensitivity analyses and cannot rescue a failed primary result.

## Target-level and time-course secondary analyses

The median 0-to-48 h delta across donors may be cross-tabulated against frozen target
direction and tested by two-sided Fisher's exact test. It is secondary because targets
are coexpressed and therefore not independent biological replicates.

Only after the 0-to-48 h result is sealed may the same fixed target groups be scored at
2, 4, 8, 12, 24 and 72 h relative to 0 h. Plot donor AUC values over time. Secondary
one-sided sign tests at the six non-primary time points use Holm correction. The time
course may locate when group separation appears; it may not redefine the 48 h endpoint,
the target set or the direction rule.

## Decision language

- **Pass:** endogenous activation trajectories separate the two frozen target groups
  across donors, supporting target-state gating as a reproducible association.
- **Fail:** the same-laboratory Arce association does not generalise to an independent
  memory-CD4 cohort; target-state gating cannot be a central result.
- **Any outcome:** no claim of direct regulation, target agency, biochemical rewiring or
  causal mechanism is authorised.
