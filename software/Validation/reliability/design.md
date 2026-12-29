# Reliability sensitivity analysis for Figure 6E

The current workbook is `Fig6.xlsx`. Its `E precision`, `E pairs` and `E sources` sheets report the sensitivity analysis. The archived shared-response plate used the filename `Fig4.pdf`. Run `python -B tools/replay.py reliability` from the repository root to verify the [aggregate results](overall.tsv).

This retrospective analysis retained the original 55 program combinations and 44 study sources. One combination lacked unique genes. We reviewed marginal measurement precision after seeing the unadjusted contrasts.

1. Derive split-panel agreement by correlating adjusted rankings of donors from disjoint gene sets within each lineage. Separate the 31 development and 13 test sources. Keep the three lineage roles separate (T, monocytes/macrophages, third population). Apply discovery role means to the same role in the test series. Within each pair and edge, attenuate both observed correlations to the lower expected precision (geometric mean of the two role agreements, lower bounded at zero). Both receive zero weight on a nonpositive edge. Average over edges, available pairs, then test sources.
2. Also report the observed difference on the subset with discovery mean agreement within 0.10 between metrics. On all pairs compare the ratios of pooled held-out between-lineage and within-lineage agreement. This aggregate errors-in-variables check assumes exchangeable halves and uncorrelated measurement errors. Do not divide by nearly zero agreement of individual programs. Generate intervals by resampling source blocks within both folds, never treating pairs as independent. Include a separate re-thinning check on sequencing counts.
3. Report individual pairs including negative estimates. For pair-specific two-sided t tests use BH over all 55 candidates (unavailable set to P = 1). Global comparisons use synchronized bootstraps for 95% intervals and BH over the prespecified sensitivity family. The measurements describe score reliability. They cannot establish a biological mechanism.

## Reading the result

In the 13 held-out sources, the mean intensity minus bias correlation was 0.1168 before matching and 0.0324 after matching. For the matched comparison, the two-sided exact P value was 0.0583 and the 95% t interval spanned −0.0011 to 0.0659. In `overall.tsv`, the figure uses `exact_p`, `t_low` and `t_high`. The bootstrap intervals and tests appear in separate columns. The four additional studies are covered in [the validation analysis](../validation/README.md).
