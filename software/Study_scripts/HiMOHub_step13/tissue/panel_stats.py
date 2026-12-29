"""Per-panel testing registers, resolved relative to the release directory."""

from source import *

rows = []


def write(panels, key, test, detail):
    for panel in panels.split():
        rows.append(
            [panel, test, str(Path(__import__("os").path.relpath(file0(key), here.parent))), detail]
        )


def desc(panels, key, reason):
    write(panels, key, "Descriptive", reason)


def post(panels, key, detail):
    write(panels, key, "Bayesian colocalization", detail)


write(
    "F4A F4B",
    "pf_both",
    "Exact paired Wilcoxon, sign-specific conjunction, BH",
    "Skin and gland paired changes. Four q values across 50 tests range from 0.00305 to 0.03510. Use pooled_q.",
)
write(
    "F4C",
    "regional_stats",
    "Two-sided paired Wilcoxon, BH",
    "125 cohort-level contrasts. Asterisks indicate q < 0.05 in the gland stratum (SS).",
)
write(
    "F4D",
    "autocorr_test",
    "Exact donor signed-rank test of Moran’s I, BH",
    "Lesional skin group q = 0.0170 across 12 spatial tests. One exemplar section shown.",
)
write(
    "F4E F4F",
    "autocorr_test",
    "Exact donor signed-rank test of Moran’s I, BH",
    "All displayed spatial clustering tests q < 0.03 across 12 comparisons. The labial gland map shows one section.",
)
write(
    "F4G",
    "transfers_joint",
    "Two-source directional partial conjunction, BH",
    "Both programs reach q < 0.05 in ten disease–tissue settings. BH spans 1,301 contrasts.",
)
write(
    "F4H",
    "pf_both",
    "Paired Wilcoxon, opposing-direction conjunction, BH",
    "PDPN family q = 0.0263 across 50 contrasts. The inference uses pooled paired changes within each tissue.",
)
write(
    "F4I",
    "joint_edges",
    "Three-way signed-rank conjunction, BH",
    "Same direction required for spatial adjacency, case bulk and reference bulk. All 656 eligible tests retained. For the three edges q = 0.0050, 0.0350 and 0.0417.",
)
write(
    "F4J",
    "coordination",
    "Signed-rank across independent source groups, BH",
    "Each arm q < 0.001 for all three pairs. Separate correction of 276 Fisher z changes found no difference at q < 0.05.",
)
desc(
    "F4K",
    "edge_profiles",
    "Original family means in named clusters. No between-cluster hypothesis was tested.",
)
post(
    "F5A",
    "gwas_family",
    "Main model H4 ≥ 0.8. Strict support also requires GWAS P < 5e-8, eQTL q < 0.05 and matching lead.",
)
write(
    "F5B",
    "ibd_genes_joint",
    "Directional partial conjunction over source groups, BH",
    "Twelve gene–site effects reached q < 0.05 across 35 comparisons. The family column here gives a single gene.",
)
write(
    "F5C",
    "ibd_opposing",
    "Two-site conjunction of two-source tests, BH",
    "CA2 is the sole opposing-direction result with q < 0.05 over 17 screens. q = 0.00120. The two sites are compared to their own controls.",
)
post("F5D", "genes80", "Reported H4 ≥ 0.8. Multiple high posterior values can share one lead.")
write(
    "F5E S6G",
    "peak_overlap",
    "One-sided enrichment under block-preserving permutation",
    "2,000 permutations. H3K4me3 upper-tail P = 0.00050, H3K27me3 P = 1.00 at each window.",
)
write(
    "F5F F5G S6H",
    "gingiva_methylation",
    "Same-direction two-study maximum P, BH",
    "q < 0.05 among 342,119 shared probes. Context counts are summaries of the selected probes.",
)
write(
    "F5H",
    "partial_retest",
    "Partial Pearson correlation, two-sided t test",
    "For cg18297349 and MZB1, base P = 0.000016 and plasma-adjusted P = 0.389. Post-selection estimates.",
)
write(
    "F5I",
    "matched_recheck",
    "Paired RNA partial association and methylation conjunction, BH",
    "All 28 pairs met q < 0.05 on both screens. Pairs share specimens across screens. No test of the change in r.",
)
write(
    "F5J",
    "rna_proxy",
    "Two-sided rank permutation within study and diagnosis, BH",
    "MZB1 stratified rho = 0.858, q = 0.00038 over 57 genes. 49,999 permutations of 25 donors.",
)
write(
    "F5K",
    "oral_parts_test",
    "Two-sided donor permutation within study, BH",
    "19,999 permutations over 25 donors. Asterisks mark q < 0.05 in the aggregate family of 114 terms.",
)
write(
    "F5L",
    "gingiva_bulk",
    "Study-specific expression models, BH",
    "GSE223924 baseline q = 0.00311. No adjusted contrast passed q < 0.05.",
)
write(
    "F5M S8E",
    "clu_endothelial",
    "Depth-adjusted HC3 model with t reference, BH",
    "For Williams subtypes q = 0.000141 arterial, 0.00689 capillary, 0.000882 venous.",
)
desc("S5A", "glomerulus_roi", "One illustrative spatial field with scale bar.")
desc("S5B", "niche_centers", "Cluster centers describe composition. Cell neighborhoods overlap.")
write(
    "S5C",
    "niche_stats",
    "Exact label permutation in shared batch, BH",
    "For N4, q = 0.192 over five niches. 74,613 assignments in 22 specimens. Plot includes 25 specimens.",
)
write(
    "S5D S5E S5F",
    "density_test",
    "Within-region permutation and specimen signed-rank test, BH",
    "LN excess q < 0.001 among 16 tests. These test excess within LN, not an LN versus control interaction.",
)
desc(
    "S5G",
    "renal_decompose",
    "Symmetric split of observed group means, with bootstrap intervals. Group comparison tests are in panel H.",
)
write(
    "S5H",
    "renal_effects",
    "Batch-adjusted HC3 model, BH",
    "All displayed glomerular and periglomerular effects q < 0.008. No spatial interaction is implied.",
)
write(
    "S5I",
    "renal_effects",
    "Batch-adjusted HC3 model, BH",
    "The seven displayed MNP genes have q < 0.001 among cross-platform targets.",
)
write(
    "S5J",
    "kidney_effects",
    "Shared-batch HC3 model, BH",
    "C1QB and C1QC retain q < 0.006 with or without MNP adjustment.",
)
write(
    "S5K",
    "neighbor_tests",
    "Within-specimen label permutation, BH",
    "Asterisks denote q < 0.05 after 499 permutations per specimen.",
)
write(
    "S5L",
    "renal_effects",
    "HC3 model with t reference, BH",
    "q < 0.024 in each displayed model for C1Q abundance within MNPs.",
)
write(
    "S5M",
    "adjacent",
    "Exact paired sign flips, BH",
    "Matched C1QC q = 0.0447, C1QB q = 0.251 and their sum q = 0.0755 over 165 outcomes.",
)
write(
    "S5N",
    "away",
    "Batch-adjusted HC3 model with t reference",
    "At 50 µm nominal P = 0.0145. Nested exclusion radii are correlated.",
)
post("S6A", "genes80", "Strict IBD signals at H4 ≥ 0.8 under the filters in F5A.")
post(
    "S6B",
    "chr5_locus",
    "H4 by context across one chromosome 5 locus. All posterior values retained.",
)
post("S6C", "gwas_family", "GWAS P values are shown alongside the maximum H4 from the source.")
write(
    "S6D S6E",
    "accessibility_test",
    "Exact library signed-rank test for Spearman correlation",
    "At 2 kb, myeloid P = 0.0625 and T cell P = 0.25 across five and three libraries. Plotted gene averages are descriptive.",
)
write(
    "S6F",
    "accessibility_test",
    "Exact signed-rank contrast of 0.5 versus 5 kb, BH",
    "Across ten tests myeloid q = 0.125 and T cell q = 0.25.",
)
write(
    "S6I",
    "gingiva_matched",
    "Partial RNA association and methylation conjunction, BH",
    "All pairs have paired_rna_q and joint_q < 0.05. Points are selected estimates.",
)
write(
    "S6J",
    "matched_recheck",
    "Partial RNA association, BH",
    "All displayed base associations have paired_q < 0.05. Intervals are pointwise and post-selection.",
)
desc(
    "S6K",
    "gingiva_26",
    "Cellular localization of candidates by mean expression across named clusters.",
)
write(
    "S6L",
    "partial_retest",
    "Partial correlations with nested covariates",
    "Post-selection model-specific P values are available per cell. Models reuse the same samples.",
)
write(
    "S6M",
    "cpg_proxy",
    "Rank correlation with 49,999 permutations within diagnosis",
    "Exploratory P = 0.00016 for a selected MZB1 locus in 36 samples.",
)
desc(
    "S7A",
    "cite_summary",
    "Cell identity reference. Median CLR by lineage and antibody across libraries.",
)
desc(
    "S7B", "cite_auc", "Overlapping training sets. Held-out library AUROCs describe classification."
)
desc("S7C", "cite_batch", "Three held-out batches with overlapping training sets.")
write(
    "S7D S7E",
    "flow",
    "Adjusted partial Pearson tests, BH",
    "Across 1,130 tests CD44 q = 0.0213 and IGHG2 q = 0.0272. Subgroup estimates are descriptive.",
)
desc(
    "S7F",
    "rarefaction",
    "Expected clone counts after downsampling without replacement. Assays have different donor sets.",
)
write(
    "S7G S7H S7I",
    "clone_tests",
    "Paired donor signed-rank tests, BH",
    "q values for cytotoxicity by visit are displayed. The table contains all 18 tests including interferon.",
)
write(
    "S7J S7K",
    "clonal_visits",
    "Friedman test in complete donors, BH",
    "For three-visit differences, T.05 q = 0.354 and T.07 q = 0.497. All three subsets were tested.",
)
write(
    "S7L S7M",
    "clone_states",
    "Paired donor signed-rank test, BH",
    "11 donors with matched visits. Cytotoxicity contrast T.05 minus T.07 q = 0.0293 across six tests.",
)
write(
    "S8A S8B",
    "transfers_joint",
    "Two-source directional partial conjunction, BH",
    "Eleven replicated PF001 contrasts with q < 0.05 across 1,301 tests. Gingival q = 0.033.",
)
write(
    "S8C S8D",
    "oral_parts_test",
    "Two-sided donor permutation within study, BH",
    "19,999 permutations over 25 donors. Among 1,710 lineage terms epithelial CXCL8 and IL1B q = 0.00251 and within-endothelial CLU q = 0.014.",
)
write(
    "S8F",
    "vascular_delta",
    "Within-donor contrast followed by depth-adjusted HC3 model, BH",
    "q = 0.00370 over three contrasts for PD versus control arterial minus capillary CLU.",
)
write(
    "S8G",
    "saliva_clu",
    "Saliva protein case contrasts, BH",
    "Aggressive and chronic forms versus health q = 0.00182 and 0.000000724. No significant difference versus gingivitis.",
)
write(
    "S8H S8I",
    "saliva_nmr",
    "Saliva NMR group contrasts, BH",
    "q < 0.05 over 42 analytes defines highlighted associations. The seven shown in I have q < 0.011.",
)
write(
    "S8J",
    "gingiva_lipids",
    "Lipid-class rank contrasts, BH",
    "Centered DG and PE q = 0.0222, TG q = 0.0272 in eight classes. Asterisks label centered tests only.",
)
write(
    "S8K S8L",
    "oral_microbes",
    "Sample-level probe rank contrasts, BH",
    "q < 0.05 across 452 probes. Selected extreme probes q < 0.0001. Donor identities unavailable.",
)
write(
    "S8M S8N",
    "oral_fungi",
    "Exact permutation across 245,157 assignments",
    "Chao1 P = 0.001701, Shannon P = 0.000816. Both BH q < 0.002.",
)
reg = pd.DataFrame(rows, columns=["panel", "test", "data", "detail"])
pan = read(here / "panels.tsv")
reg = reg.set_index("panel").loc[pan.panel].reset_index()
assert reg.panel.is_unique and len(reg) == len(rows) == len(pan)
for f in reg.data:
    assert (here.parent / f).is_file(), f
reg.to_csv(here / "stats.tsv", sep="\t", index=False)
