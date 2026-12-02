# Pre-specification: mechanism tests M22 (direct binding), M23 (timing), M24 (co-activator promoter logic)

Written before any of these statistics was computed. Registered 2026-10-24. Part of the mechanism
plan in `NOTES.md`. It adopts the design proposed on 24 Oct (M22–M24 table and scripts) and changes it
where our data or earlier results require; every change is listed under "Deviations".

Common to all three: census = non-self edges of `results_data/census/census_master_edges.csv.gz`
(83,489 edges; `kind` rev/stable; orientation from `direction`). Plus-one Monte Carlo p-values. Seed
20261024. No result of any of the three tests has been looked at.

## M22. Direct TF binding on reversing versus stable edges

Question: are reversal edges of a TF more often directly bound by it than its stable edges? More
binding supports regulator-level switching at the bound site (H2); no difference fits indirect or
target-side mechanisms (H1, H3).

- TFs: STAT5B, STAT3, GATA3, BATF, and CBFB scored through RUNX1 ChIP (CBFB does not bind DNA).
- Binding: ChIP-Atlas hg38 target-gene tables (`data/external/chipatlas/<antigen>.<w>.tsv`). A
  gene is bound if its score is > 0 in at least one primary T-cell experiment of the antigen (cell
  types matched by the anchored regex in `scripts/mechanism/direct_binding_preflight.py`); genes
  absent from the table are unbound. Primary window ±5 kb of the TSS.
- Gate (per TF, run first): among atlas-measured genes other than the TF itself, genes changed by
  the TF's own knockdown (adjusted p < 0.1 in Rest or Stim48hr, `GWCD4i.DE_stats.h5ad`) must be
  enriched for binding, one-sided Fisher p < 0.05 and odds ratio > 1.25. At least 3 TFs must pass,
  otherwise M22 is reported as not informative.
- Primary statistic: Mantel–Haenszel odds ratio of binding, reversal versus stable census edges,
  over strata = regulator × target `baseMean_Rest` quartile (quartiles over the focal edges), on
  gate-passing TFs only. Two-sided permutation p from shuffling binding labels within strata
  (B = 10,000). 95% interval from 2,000 regulator-cluster bootstrap resamples. Leave-one-regulator-
  out range.
- Decision: OR > 1 with p < 0.05 supports direct switching (H2). Otherwise reversal edges are not
  more often bound than stable edges.
- Secondary, descriptive: ±1 kb and ±10 kb windows; a second tier adding Jurkat and T-ALL lines;
  binding in at least 2 primary experiments where 2 exist; per-TF odds ratios.

## M23. Timing model

Question: does a knockdown's displacement along the activation trajectory, times each target's
own activation slope, predict which edges reverse and in which direction (H1)?

- Slopes: frozen step 0a features (`results_data/mechanism/gse140244_trajectory_features.tsv`):
  Rest uses `slope_rest` (0→8 h), Stim48hr uses `slope_48` (24→72 h).
- Displacement per regulator and state: weighted least squares (weights 1/lfcSE²) of the
  regulator's atlas log2FC on the slope, with one intercept per gene-level expression stratum (5 × 5
  quintiles of each gene's median baseMean in Rest and in Stim48hr across census regulators). It is
  fitted only on genes that are not census edges of that regulator, so every census edge is
  predicted out of sample. Per-regulator p-values are not computed (step 0b decision).
- Prediction for each census edge with slopes: pred_s = displacement_r,s × slope_g,s.
- Statistics: P1, excess reversal rate = P(reversal | predicted flip) − P(reversal | predicted no
  flip), where a predicted flip is sign(pred_Rest) ≠ sign(pred_48). P2, orientation concordance =
  share of reversal edges with sign(pred_48 − pred_Rest) equal to the observed orientation (gained
  positive, lost negative).
- Null A: shuffle the reversal and orientation labels jointly among each regulator's scored edges
  (B = 10,000). Null B: shuffle (slope_rest, slope_48) pairs across genes within quartiles of the
  GSE140244 donor-median 0→48 h change, re-estimating every displacement each time (B = 1,000).
- Decision: H1 is supported only if P1 > 0 and P2 > 0.5 each beat both nulls at one-sided p <
  0.025 (Bonferroni over the two statistics). Otherwise H1 is not supported.
- Descriptive: the number of regulators whose displacement changes sign between states (H1b).

## M24. Co-activator promoter logic

Question: within CCNC and SAGA subunits, do reversal edges point to targets of a different core-
promoter class or induction behaviour than stable edges of the same regulator?

- Regulators: CCNC plus the six SAGA subunits carrying at least 100 reversals (TADA2B, SGF29,
  SUPT7L, TAF6L, SUPT20H, TADA1). Secondary: CCNC alone; SAGA alone.
- Target features: TATA box = EPD 006 `TATA-box` flag of the gene's representative promoter (`_1`),
  mapped to Ensembl through `promoter_ensembl.txt`; CpG island = any UCSC hg38 `cpgIslandExt` island
  overlapping TSS ± 1 kb of that promoter; induction burst = maximum over 2–48 h of the GSE140244
  donor-median log2 CPM change from 0 h (frozen 0a trajectories); peak time = its argmax.
- Primary statistics, edge level: Mantel–Haenszel odds ratios for TATA presence and for CpG-island
  absence, reversal versus stable edges, and the difference in mean induction burst, over strata =
  regulator × target `baseMean_Rest` quartile. Two-sided permutation p from shuffling reversal
  labels within strata (B = 10,000). Holm correction across the three features.
- Sensitivity: strata also crossed with tertiles of |0→48 h change|, so promoter class is tested
  separately from induction.
- Decision: a feature with Holm p < 0.05 supports a promoter-class or induction difference at
  co-activator reversal targets. A null keeps the co-activator hypothesis untested, not refuted:
  promoter class is a coarse proxy for co-activator competition.
- Secondary, descriptive: the frozen 631 single-orientation targets among the 910 with ≥2
  reversals (`target_theory_decisive.json`, reproduced and asserted), lost versus gained in TATA,
  CpG island, burst and peak time. This contrast is confounded with induction, since lost targets
  are induced, so it is reported without a confirmatory p-value.

## Deviations from the 24 Oct proposal, and why

1. Binding windows ±2 kb and ±50 kb are replaced by ±5 kb, with ±1 and ±10 kb as sensitivities,
   because ChIP-Atlas target tables exist only at 1, 5 and 10 kb.
2. The gate's responders are the TF's own knockdown DE genes (either state) among all measured
   genes, not its census edges. Census edges require significance in both states, which would make
   the instrument check depend on the tested population.
3. The M22 odds ratio is stratified by regulator × expression quartile, not by regulator alone, so
   the point estimate and its permutation null adjust for the same confounder.
4. M23 displacement is fitted genome-wide on non-census genes, not on stable census edges. Fitting
   on stable edges predicts those same edges in sample and inflates the statistic against Null A.
   Null B re-estimates displacement for every shuffle.
5. M23 uses the frozen 0a slopes (0→8 h and 24→72 h) instead of 4–8/0 h and 48/8 h.
6. M24 uses the paper's frozen 910/631 target definition. The proposal's (≥2 reversals and ≥1 stable
   edge) is a different set.
7. M24 controls for induction in a sensitivity analysis, and the target-level lost-versus-gained
   comparison is descriptive, because lost targets are induced and both TATA and CpG-island class
   track inducibility.

## Outputs

`scripts/mechanism/m22_direct_binding.py`, `m23_timing_model.py` and `m24_coactivator_promoter.py`
write `results_data/mechanism/m22_*.json`, `m23_*.json` and `m24_*.json`. Each script refuses to run
if this file's SHA256 differs from `PRESPEC_mechanism_M22_M24.sha256`.
