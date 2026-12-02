# Pre-specification: regulator-side closure of the reversal mechanism (step 1)

Written before any statistic was computed. Registered 2026-10-23. Part of the mechanism plan in
`NOTES.md` ("Mechanism plan after the chromatin results, 23 October 2026").

## Question

Do regulators whose knockdown, or whose own expression, changes between Rest and Stim48hr carry
more reversals? If they do, the explanation that the knockdown itself changed between states (or
that the regulator's abundance changed) is reopened. If they do not, the regulator side is closed
for these two variables and the target-side reading stands. Earlier work tested only the level of
on-target efficacy (`results_data/census/reversal_quality_confound.json`, rho 0.043), never its
change between states.

## Universe, fixed

Regulators in the frozen census (`results_data/census/census_master_edges.csv.gz`) with at least
10 non-self census edges. Outcome per regulator: reversal fraction, reversals divided by non-self
census edges. Regulators with a missing exposure are dropped from that exposure's test and the drop
is recorded.

## Exposures

- **E1, change in knockdown depth.** The regulator's own-gene log2 fold change in its own
  knockdown row of `GWCD4i.DE_stats.h5ad` (layer `log_fc`, column = regulator Ensembl ID), at
  Stim48hr minus Rest. `ontarget_effect_size` is not used: its range (-58.5 to 7.1) shows it is a
  test statistic, so its change mixes depth with power. Missing when the regulator's gene is not
  among the measured genes.
- **E2, change in the regulator's own expression.** log2(target_baseMean + 1) at Stim48hr minus
  Rest, from the same two rows.

## Primary tests

For each exposure, Spearman rho between reversal fraction and the absolute change (|E1|, |E2|).
Two-sided permutation p from 20,000 permutations of the exposure across regulators, seed
20261023. Holm correction across the two primary tests. 95% interval from 2,000 bootstrap
resamples of regulators.

## Decision rule

An exposure reopens the regulator-side explanation only if its Holm-adjusted p < 0.05 and rho >=
+0.10, the direction the explanation predicts (bigger change, more reversals). Any other outcome,
including a significant negative rho, closes it for that exposure. A negative rho would be
reported as its own finding, not as support.

## Secondary, descriptive only

Signed versions of E1 and E2; Spearman partial correlations controlling for log(non-self census
edges); a quasi-binomial GLM of reversal counts on standardised |E1|, |E2| and log(edges); and E1
recomputed from guide-level knockdown fractions in
`results_data/response_shape/source/guide_kd_efficiency.suppl_table.csv`
(1 - guide_mean_expr / ntc_mean_expr, averaged over guides). None of these can overturn the
primary decision.

## Outputs

`scripts/mechanism/regulator_side_closure.py` writes
`results_data/mechanism/regulator_side_closure.json` and `_regulators.tsv`, and refuses to run if
this file's SHA256 differs from `PRESPEC_mechanism_step1_regulator_side.sha256`.
