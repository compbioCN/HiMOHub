from pathlib import Path
import pandas as pd
import csv

P = Path(__file__).resolve().parent
v = P.parents[1] / "program_catalog/phenotype"
for f, tag in [("paired_donors", "bcell_points"), ("outcomes", "bcell_tests")]:
    d = pd.read_table(v / (f + ".tsv")).query(
        "target=='B · IFN response' and source in ['Crohn','Sepsis']"
    )
    if tag == "bcell_tests":
        d = d.query("axis=='PC1'")
    d.drop(columns=["donor", "PC2", "PC3"], errors="ignore").to_csv(
        P / (tag + ".tsv"), sep="\t", index=False
    )
db = []
ts = []


def add(n, data, legend, test, dk, detail):
    name = "states/" + data + ".tsv"
    stname = "states/" + dk + ".tsv"
    for s in [name, stname]:
        assert (P.parent / s).is_file(), s
    db.append([n[:-1], n, name, legend])
    ts.append([n, test, stname, detail])


add(
    "F9A",
    "site_pairs",
    "Associations of cytotoxic lymphocyte activity with the combined interferon (IFN) and S100 score. Each line connects the mean Pearson correlations in blood and local samples for the same diagnosis. These are separate cohorts from 78 sources, comprising 2,703 blood and 2,472 local case records. DM, dermatomyositis. PsO, psoriasis. RA, rheumatoid arthritis. SSc, systemic sclerosis. COPD, chronic obstructive pulmonary disease. UC, ulcerative colitis. SjD, Sjögren disease. AAV, ANCA-associated vasculitis. CD, Crohn disease.",
    "Paired t test across diagnoses and exact two-sided sign flips",
    "summary",
    "The largest eligible series per source group contributed its within-study case correlation. Study means within each diagnosis and compartment received equal weight. The local minus blood mean was 0.838 (95% CI 0.720–0.956), BH q = 4.90 × 10⁻⁶ over 240 tests. Exhaustive sign flips gave P = 0.000977, q = 0.0313. The 5,175 records include sample-level and individual-level analysis units.",
)
add(
    "F9B",
    "summary",
    "Local minus blood differences in correlation across 11 diagnoses. The upper four rows use cytotoxic lymphocyte activity as the outcome. The lower rows use T cell markers, cytotoxic effector genes and the effector score adjusted for T cell markers, each compared with the IFN and S100 score. Dots and lines are diagnosis means and 95% confidence intervals (CIs).",
    "Paired t tests on diagnosis averages",
    "summary",
    "Within-study residuals were standardized before averaging gene scores. IFN and S100 share no genes here. Each target excludes both sets of anchor genes. The final row correlates residuals of both variables after removing T cell markers. BH across 240 program comparisons and separately across 16 marker comparisons.",
)
for k, site, t in [("C", "blood", "−0.466"), ("D", "ileum", "0.515")]:
    add(
        "F9" + k,
        "paired_cells",
        "The "
        + site
        + " of 64 IBDverse donors with CD. Each point is one donor. All-cell pseudobulk scores give r = "
        + t
        + ". Lines show ordinary least squares fits with pointwise 95% confidence bands."
        + (
            ""
            if k == "C"
            else " The difference between paired ileal and blood correlations was 0.981 (95% CI 0.748–1.214, q = 2.72 × 10⁻¹¹)."
        ),
        "Pearson correlation and paired donor jackknife",
        "cell_correlation",
        "A donor contributed ≥20 cells and ≥10,000 counts for each required lineage in both tissues. BH across 44 correlations. Paired delete-one donor jackknife with a t reference on 63 degrees of freedom, BH across eight differences in states/paired_difference.tsv.",
    )
add(
    "F9E",
    "cell_correlation",
    "The same 64 donors. Each row links the correlations of the combined IFN and S100 score with a cell fraction, an all-cell expression score or a T cell pseudobulk score. MNP denotes monocytes and macrophages. The blood T cell fraction fell as the IFN and S100 score rose (r = −0.723).",
    "Paired donor jackknife",
    "paired_difference",
    "For T cell fraction, the ileum minus blood correlation was 0.935 (BH q = 1.52 × 10⁻⁷). For the cytotoxic program measured within T cells it was 0.217 (95% CI −0.114 to 0.548, q = 0.312). Eight comparisons.",
)
for k, feat, ds in [
    ("F", "T cell lineage markers", "−0.422 in CD and −0.499 in UC"),
    ("G", "cytotoxic effector genes", "0.400 in CD and 0.420 in UC"),
]:
    add(
        "F9" + k,
        "mucosa_participants",
        "Mucosal expression of "
        + feat
        + " in 118 CD and 68 UC participants in IBDome. The standardized residuals give partial r = "
        + ds
        + ". Lines show within-diagnosis fits with pointwise 95% confidence bands.",
        "Covariate-adjusted Pearson correlation",
        "mucosa_correlation",
        "Adjustment for age, sex, ileal location, previous resection, center and PTPRC, CD68 and EPCAM expression. BH across 18 tests. Separate CD and UC models.",
    )
add(
    "F9H",
    "mucosa_correlation",
    "Partial correlations with 95% CIs in the two IBDome groups. The first row adjusts for clinical covariates. The next three rows also adjust for PTPRC, CD68 and EPCAM. After this adjustment, T cell lineage markers and effector genes have opposing associations.",
    "Partial Pearson correlations",
    "mucosa_correlation",
    "Clinical covariates are age, sex, ileal tissue, resection and center. Marker adjustment estimates residual association conditioned on three transcripts. CIs use the Fisher transformation and residual degrees of freedom. BH across 18 comparisons.",
)
add(
    "F9I",
    "trial_correlation",
    "Correlations of changes in the combined inflammation score and cytotoxic activity within the same individual, adjusted for study arm. Follow-up times were 8 weeks for CD, 6 weeks for UC and 4, 12 and 12 weeks for the three PsO series. The five series contain 106, 65, 27, 55 and 33 paired records, respectively. Intervals are 95% CIs.",
    "Arm-adjusted partial correlations",
    "trial_correlation",
    "Changes are follow-up minus baseline in units of the baseline SD. Fisher CIs and two-sided t tests with BH across 45 models. CD, UC and brodalumab series also contributed to the cross-sectional analysis. These correlations measure joint change and do not estimate causal treatment effects.",
)
add(
    "F9J",
    "trial_participants",
    "Paired changes in ileal CD samples from 67 ustekinumab and 39 placebo participants in GSE112366. The lines are arm-specific fits with pointwise 95% confidence bands. The arm-adjusted association across participants is shown in I.",
    "Partial Pearson correlation with study arm as covariate",
    "trial_correlation",
    "The same CD analysis as in I. Partial r = 0.611 (95% CI 0.475–0.719), BH q = 4.92 × 10⁻¹¹.",
)
add(
    "S15A",
    "projection_heldout",
    "Blood program scores from 309 donors, covering 1,139,934 T cells and monocytes or macrophages (MNP). Within each cohort, donors are ordered by the first principal component fitted to the other four cohorts. Each column is a donor. Column widths vary between cohorts. IFN, interferon response. Early, immediate early inflammatory response. SLE, systemic lupus erythematosus. CD, Crohn disease. RA, rheumatoid arthritis. JDM, juvenile dermatomyositis.",
    "Leave-one-cohort-out principal component analysis",
    "heldout_axes",
    "The eight donor inputs are in program_catalog/phenotype/donor_scores.tsv. Program scores were residualized for both lineage fractions, log counts and available age, sex and batch covariates within cohort. Rows are standardized within cohort and clipped to ±2.4 SD for color. Orientations were aligned after fitting.",
)
add(
    "S15B",
    "axis_scores",
    "Fraction of the eight-dimensional variance captured in each held-out cohort by the leading axis fitted in the four other cohorts. The largest average contributions are IFN responses in MNP and T cells, followed by T cell proliferation.",
    "Out-of-cohort projection",
    "axis_scores",
    "Ratio of the variance along the unit first loading vector to the sum of the eight input variances in each held-out cohort. The leading axis ranked first in every fit. This is a descriptive measure of transfer.",
)
add(
    "S15C",
    "phenotype_transfer",
    "Held-out differences in mean log density for Gaussian mixtures with K components relative to a single multivariate Student distribution. Positive values favor the mixture. Each donor cohort or bulk diagnosis was held out in turn. Means and 95% t intervals summarize five single-cell and eleven bulk folds per compartment. All 27 two-component training fits had one estimated density maximum.",
    "Leave-one-diagnosis-out predictive log density",
    "heldout",
    "Full covariance mixtures with 15 initializations. Blood donors used three principal components refitted in each fold. Bulk series used IFN, S100 and cytotoxic scores in 2,703 blood and 2,472 local records. Fold intervals are descriptive because training sets overlap. Modes were located by a numerical search on the Gaussian ridgeline in states/density_modes.tsv.",
)
for k, dx, n, r in [("D", "CD", 91, "0.735"), ("E", "sepsis", 21, "0.883")]:
    add(
        "S15" + k,
        "bcell_points",
        f"Projection to {n} blood donors with {dx}. The IFN and cell-cycle axis learned in SLE was compared with IFN expression in B cells, a separate lineage excluded from the fit. The partial correlation is {r}. Lines show fits to standardized residuals with pointwise 95% confidence bands.",
        "Partial Pearson correlation",
        "bcell_tests",
        "Fixed loadings from 162 SLE donors, distinct from the five-fold axis estimates in A and B. Target lineage depth and fraction were added to the source adjustment model. BH across 57 projection tests in program_catalog/phenotype/outcomes.tsv.",
    )
for k, t, r in [("F", "MNP", "0.667"), ("G", "all cells", "−0.029")]:
    add(
        "S15" + k,
        "matched_points",
        "Blood and ileal IL1R2-associated myeloid response in "
        + t
        + " from 64 paired CD donors (r = "
        + r
        + "). The same 29 genes were used in F and G. Each dot represents one donor. Lines and ribbons show linear fits to standardized residuals and pointwise 95% confidence bands.",
        "Partial Pearson correlation",
        "matched_tracking",
        "Gene z scores were averaged in each site and cell compartment. Both scores were adjusted for age, sex, ileal inflammation, log counts and log cell numbers at both sites. BH across 224 matched-gene tests. Tests using all available genes are in states/tracking.tsv.",
    )
add(
    "S15H",
    "gene_points",
    "IL1R2 transcript abundance in MNP from the same donors. The cross-site correlation for IL1R2 alone was 0.113. The score of the remaining 28 genes had r = 0.647, a difference of 0.535 (95% CI 0.261–0.808, q = 0.0021).",
    "Partial Pearson correlation and paired jackknife",
    "gene_vs_rest",
    "The plotted gene q value is from 58 gene-by-compartment tests in states/individual_genes.tsv. The difference compares the score of the remaining genes against each single gene with paired donor jackknife and BH across 58 contrasts.",
)
add(
    "S15I",
    "individual_genes",
    "Cross-site partial correlations for the seven program members meeting q < 0.05 in MNP and for IL1R2. Intervals are Fisher 95% CIs. The gene-level screen was performed within the selected program.",
    "Partial Pearson correlations",
    "individual_genes",
    "Age, sex, ileal inflammation, log counts and cell numbers as in F. BH across 29 genes in MNP and in all-cell pseudobulk. The analysis is exploratory following selection of this program.",
)
add(
    "S15J",
    "tracking_difference",
    "Differences between the blood–ileum correlations of a lineage and all cells using the same genes and donors. All five contrasts with q < 0.05 are shown. Positive values indicate stronger correlation within the named lineage. The IL1R2 program shows a difference of 0.696 (95% CI 0.297–1.094).",
    "Paired donor jackknife",
    "tracking_difference",
    "At least 70% of program genes had to be eligible at both sites. Scores were refitted after deletion of each donor. Two-sided t tests used 63 degrees of freedom and BH adjustment over all 112 contrasts. Intervals represent 95% CIs.",
)
results = [
    [
        "F9",
        "炎症与细胞毒活性的关联在血液和局部样本中方向相反",
        "11 种疾病的 78 个来源合计 5,175 条病例分析记录。联合干扰素与 S100 评分和细胞毒程序的平均相关在血液为 −0.275，在局部样本为 0.563，11 个病种均呈相同方向差异。64 名克罗恩病患者的配对数据复现了这种反转（血液 r = −0.466，回肠 r = 0.515，差异 q = 2.72 × 10⁻¹¹）。血液中的 T 细胞比例随炎症评分上升而下降。T 细胞内部的细胞毒程序变化较弱。另有 186 名肠病患者的黏膜结果显示，校正三种细胞标志后，T 细胞标志和效应基因与炎症评分呈相反关联。",
        "同样的炎症评分在血液和局部组织中与细胞毒活性有何关系？",
        "Inflammation and cytotoxic lymphocyte activity in blood and local tissues",
    ],
    [
        "S15",
        "跨疾病连续炎症梯度与细胞特异的血液和回肠关联",
        "309 名供者的首要血液梯度以髓系和 T 细胞干扰素反应及 T 细胞增殖为主。留出验证未显示可稳定推广的离散分型。64 名克罗恩病患者中，IL1R2 相关的 29 基因程序在单核和巨噬细胞中的血液与回肠偏相关为 0.667，使用同样基因汇总全部细胞时为 −0.029（相关差 0.696，q = 0.0248）。去掉 IL1R2 后的其余 28 基因仍有 r = 0.647，高于 IL1R2 基因自身的 0.113（差异 q = 0.0021）。",
        "哪些跨疾病炎症特征可连续描述，哪些血液与肠道的关联需要在特定细胞内测量？",
        "Continuous blood phenotypes and lineage-specific correspondence between blood and ileum",
    ],
]
for nm, h, r in [
    ("panels", ["figure", "panel", "data", "legend"], db),
    ("stats", ["panel", "test", "data", "detail"], ts),
    ("results", ["figure", "title", "summary", "question", "english_title"], results),
]:
    with (P / (nm + ".tsv")).open("w") as out:
        w = csv.writer(out, delimiter="\t", lineterminator="\n")
        w.writerow(h)
        w.writerows(r)
