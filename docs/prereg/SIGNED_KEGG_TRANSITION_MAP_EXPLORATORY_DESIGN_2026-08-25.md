# Signed KEGG transition map: exploratory design

**Frozen:** 25 August 2026, before pathway-specific signed-bias values were computed  
**Status:** outcome-aware exploratory repository diagnostic; not a preregistration  
**Manuscript boundary:** no manuscript, abstract, figure-number, or submission-file change is authorised

## Question

Within the both-state-significant trans-edge census, which KEGG pathways contain mostly sign-stable regulator-target relationships, which contain more reversals, and do their reversals lean toward lost-on-activation or gained-on-activation orientation after target and regulator opportunity are considered?

This is not a test of pathway activation, suppression, biochemical rewiring, Treg identity, or direct mechanism.

## Frozen inputs and universes

- `results_data/census/census_master_edges.csv.gz`;
- the pinned `MSigDB C2:CP:KEGG_LEGACY v2026.1.Hs` GMT and metadata;
- the KEGG BRITE category map;
- the exact corrected 113-term family released by `unique_reversal_target_kegg_ora_filtered_exploratory.json`.

The figure must reproduce these census totals before analysis:

- 83,489 non-self edges significant in both Rest and Stim48;
- 79,110 sign-stable edges;
- 4,379 reversing edges: 2,298 lost on activation and 2,081 gained on activation;
- 1,445 unique targets touched by lost edges and 1,412 touched by gained edges;
- 1,165 lost-only targets, 280 mixed-direction targets, and 1,132 gained-only targets; union 2,577.

Every descriptive panel uses all 4,379 reversals. `Sign-stable` means that the effect sign is shared between Rest and Stim48; it does not mean unchanged magnitude.

## Pathway family

Use the exact corrected 113-term family only. Human Diseases and Drug Development remain excluded, and eligible full-census target membership remains 15--200. Do not add current/live KEGG terms or remove terms after viewing direction results.

Targets and edges may belong to multiple pathways. Counts are valid within a pathway but are not additive across pathways.

## Descriptive estimands

For each pathway, using target-side annotation only, report:

- total both-state-significant trans dyads;
- sign-stable, lost and gained dyads;
- reversal fraction `(lost + gained) / all pathway dyads`;
- lost fraction among reversals `lost / (lost + gained)`;
- unique lost-associated, gained-associated and mixed-direction targets.

These values retain all regulator-target dyads but are descriptive because dyads sharing a regulator or target are dependent.

## Signed target-level test

For every target `t`, define:

- `N_t`: all both-state-significant trans edges incident on the target;
- `P_t`: those edges with positive Rest effect;
- `K_t`: reversing incident edges;
- `L_t`: lost-on-activation incident edges.

Under the target-conditioned null,

`L_t ~ Hypergeom(N_t, P_t, K_t)`.

The target contribution is the centred score

`U_t = L_t - K_t P_t / N_t`.

For pathway `j`,

`Z_j = sum(U_t) / sqrt(sum(Var[L_t]))`

over its informative member targets. Positive values indicate excess lost orientation and negative values indicate excess gained orientation. Each target contributes once to a pathway regardless of its number of reversal edges. Mixed targets remain in the analysis.

An informative target must have at least one reversal, at least one non-reversal edge, both Rest-effect signs available, positive finite hypergeometric variance, and non-degenerate support. All 4,379 reversals remain in the descriptive panels; edges from non-informative targets are explicitly counted as not calibratable and are never silently discarded. A pathway enters the signed test only with at least 10 informative targets.

## Nulls and gates

Run 20,000 fixed-seed draws for each null.

1. **Target-conditioned primary:** independently draw each informative target's `L_t` from its exact hypergeometric distribution. This fixes `N_t`, `P_t`, `K_t`, pathway membership and the 113-term family.
2. **Regulator-margin sensitivity:** permute lost/gained labels within each regulator across the fixed 4,379 reversal dyads, preserving every regulator's lost/gained burden. Recompute target and pathway scores. This is a complementary sensitivity, not a joint null.

Because the regulator-margin null need not be centred at zero, calibrate each null family `q` separately. For every tested pathway `j`, compute

`T_qj = (Z_observed,j - mean_q[Z_null,j]) / sd_q[Z_null,j]`

and apply the identical centring and scaling to that null family's draws. The two-sided global statistic is `max_j |T_qj|`. Report plus-one Monte Carlo p-values. Do not combine the two p-values. Named-pathway inferential localisation opens only if both global gates have `p < 0.05` and the observed statistic exceeds the corresponding 95th null percentile. A named pathway is called only if the signs of `Z_observed,j - mean_q[Z_null,j]` agree between nulls and its two-sided single-step maxT `p < 0.10` under both nulls.

Failure of either global gate produces `NO_ROBUST_PATHWAY_LOCALISATION`. Descriptive pathway composition remains viewable, but no pathway is called important, lost, gained, activated, suppressed, or rewired.

## One integrated diagnostic figure

Use one A4 page with four panels:

1. all 4,379 reversal dyads split into lost and gained;
2. the disjoint target overlap: 1,165 lost-only, 280 mixed, 1,132 gained-only, with the 1,445/1,412 membership totals and 2,577 union;
3. all 113 filtered pathways plotted by reversal fraction (movement in sign) and lost fraction (orientation), with point size indicating reversal-dyad coverage; the global census references are shown and only prospectively fixed T-cell-axis labels are annotated;
4. the two global null distributions and observed statistics; named pathway localisation is shown only if both co-gates pass.

Use red plus a downward marker for lost and teal plus an upward marker for gained. Provide the complete pathway table as the data alternative.

## Allowed conclusion

The diagnostic may describe how the complete reversal census is distributed across filtered KEGG annotations and whether a calibrated signed pathway tilt is robust to both nulls. It cannot establish pathway activity or mechanism. It cannot be promoted to the current manuscript without a separate scientific decision after the complete audit.
