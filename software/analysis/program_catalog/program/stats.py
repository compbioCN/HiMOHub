"""Panel-level test dictionary. Data paths are relative to the network history release."""

from helpers import *

panels = df("panels").set_index("panel")
m = {}


def add(name, letters, test, detail, source=None):
    for k in letters:
        panel = name + k
        assert panel in panels.index and panel not in m
        m[panel] = dict(
            panel=panel,
            test=test,
            data="program/" + source if source else panels.loc[panel, "data"],
            detail=detail,
        )


pc = "Directional partial conjunction across diagnoses and source groups"
h = "Linear regression with HC3 standard errors"
t = "Two-sided paired t test in matched donors"
d = "Descriptive"
a = "annotation_tests.tsv"
add(
    "F2",
    "A",
    pc,
    "Each connection passes BH q < 0.05 across 3,034 tests. Edge width encodes −log10 q.",
)
add(
    "F2",
    "BC",
    h,
    "BH q from the disease-exclusion screen. Squares outlined in black have q < 0.05.",
)
add(
    "F2",
    "DEFJK",
    "Two-sided Mann–Whitney U",
    "Unadjusted donor distributions. P is shown. BH q covers all five displayed score contrasts.",
    a,
)
add(
    "F2",
    "G",
    h,
    "The q column covers all individual-gene donor regressions in the adjusted screen.",
)
add(
    "F2",
    "H",
    pc,
    "Colored points pass BH q < 0.05 across 1,619 tests of gene and identity. No inference treats genes as independent donors.",
    "gene_pc.tsv",
)
add(
    "F2",
    "I",
    h,
    "BH q from the complete adjusted gene screen. Vertical offsets and colors identify cohorts.",
)
add(
    "F2",
    "L",
    h,
    "BH q covers all epithelial score models. Expression models include marker and depth covariates.",
)
add(
    "F2",
    "MN",
    "Partial correlation of ranks",
    "The t test on rank residuals accounts for diagnosis. P is two-sided. The two datasets share a source. BH q covers these two analyses.",
    a,
)
add("F2", "O", h, "Black outlines indicate BH q < 0.05 in the epithelial gene screen.")
add(
    "F3",
    "A",
    pc,
    "BH q < 0.05 among 4,392 eligible comparisons. The community assignment is descriptive. The network uses pairwise disjoint genes.",
)
add(
    "F3",
    "B",
    "Two-sided partial-correlation t test",
    "Each source contributes one case–reference contrast. The P column tests zero partial correlation. Fisher intervals use residual degrees of freedom.",
)
add(
    "F3",
    "C",
    "Two-sided partial-correlation t test",
    "The q column is BH adjusted across 17,690 source-level associations. Cross-diagnosis replication is in cross_network.tsv.",
)
add(
    "F3",
    "D",
    "Two-sided partial-correlation t test",
    "BH q covers all 30 assessed links per model. Models differ in adjustment for T cell IFI44L activity.",
)
add(
    "F3",
    "E",
    "Welch t test of Fisher z values",
    "P = 0.00795 across source-level estimates. Random-effects means and 95% intervals use Fisher z. The site contrast is exploratory.",
)
add(
    "F3",
    "FG",
    "Two-sided partial-correlation t test",
    "P tests the partial correlation within one group. The comparative test uses independent group Fisher z values and is reported in I.",
    "network.tsv",
)
add("F3", "H", h, "BH q is calculated across adjusted donor program regressions.")
add(
    "F3",
    "I",
    "Two-sided difference of Fisher z values",
    "BH q covers 4,609 comparisons. The bootstrap resamples donors within each arm and re-estimates covariate effects 1,500 times.",
)
add(
    "F3",
    "J",
    "Wald test with donor bootstrap SE",
    "BH q covers 12 tests. Percentile intervals use 1,000 donor resamples of all five lineages jointly. Batch 4 is a subset.",
)
add(
    "F3",
    "K",
    "Wald test of paired changes in partial r",
    "Donors were resampled 2,000 times within each source for both models jointly. BH q covers 18 changes. The 106 lupus-project donors also meet the abundance screen thresholds.",
)
add(
    "F3",
    "L",
    "Two-sided partial-correlation t test",
    "The q column uses BH adjustment across 36 models. Cross-source replication P = 0.000146 and BH q = 0.000195 over four models in abundance_summary.tsv.",
)
add(
    "F3",
    "M",
    "Two-sided Wald test with donor influence-function SE",
    "BH q covers all component and total contrasts. RNA share and within-lineage expression are two terms in the full decomposition.",
)
add(
    "S2",
    "ABCDE",
    d,
    "UMAP density in each assay. This is a profile distribution without a donor contrast.",
)
add(
    "S2",
    "FGHIJ",
    "Joint one-sided signed-rank test",
    "Joint P is the larger of two within-assay P values for positive source medians. It does not compare assays. BH q covers five lineage tests.",
    a,
)
add(
    "S2",
    "KLMNO",
    "Joint one-sided signed-rank test",
    "An asterisk denotes BH q < 0.05 across 300 marker and lineage combinations after taking the larger assay P.",
)
add(
    "S2",
    "PQ",
    d,
    "Source-weighted median marker enrichment. Individual marker tests appear in K–O.",
)
add(
    "S2",
    "R",
    d,
    "Area encodes the median score in shared tissue and lineage combinations. The assays lack one-to-one donor matching.",
)
add(
    "S3",
    "ABC",
    d,
    "The heatmap counts independent contributing source groups. Counts carry no statistical test.",
)
add(
    "S3",
    "DE",
    d,
    "Refits and donor resamples share observations. Similarity and overlap measure stability.",
)
add(
    "S3",
    "F",
    "Two-sided Spearman correlation",
    "The largest nominal P among six selected donor-level correlations is shown. Program priors and RNA samples overlap.",
)
add(
    "S3",
    "G",
    "Two-sided Spearman correlation",
    "P for the donor-level rank correlation between DUOX score and matched Spectra activity. Both methods use the same data.",
    "spectra_corr.tsv",
)
add(
    "S3",
    "HIJ",
    pc,
    "Max q is the largest of three separately BH-adjusted q values from full, source-excluded and diagnosis-excluded gene voting. This summarizes stability in the same atlas.",
)
add(
    "S3",
    "KLMN",
    h,
    "The q column reports q_adj for the adjusted comparison after refitting the family graph without target disease sources.",
)
add(
    "S4",
    "AEHIL",
    t,
    "The q column reports BH adjustment over 378 matched comparisons. Error bars are 95% t intervals.",
)
add(
    "S4",
    "BCDFGM",
    t,
    "Two-sided P for within-pair changes. Full BH q values are available for all 378 estimates.",
    "matched.tsv",
)
add(
    "S4",
    "JK",
    "Two-sided Spearman correlation",
    "P tests the association of matched PF030 and DUOX shifts. BH q covers two analyses. The projects share a source.",
    a,
)
add(
    "S4",
    "N",
    h,
    "Outlined cells pass BH q < 0.05 across brain program estimates for this age and covariate specification.",
)
add("S4", "O", h, "BH q is across the cortical gene class under the same age cutoff.")
add(
    "S4",
    "P",
    h,
    "The q column uses BH adjustment within each age cutoff and covariate set. Age subsets overlap.",
)
assert set(m) == set(panels.index), set(panels.index) - set(m)
v = pd.DataFrame([m[k] for k in panels.index])
assert all((here.parent / k).is_file() for k in v.data)
put(v, "stats")
