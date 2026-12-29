from branch import *

panels = []
stats = []
results = []


def item(fig, k, file, txt, test, method):
    panel = fig + k
    panels.append(dict(figure=fig, panel=panel, data="ecology/" + file + ".tsv", legend=txt))
    stats.append(dict(panel=panel, test=test, data="ecology/" + file + ".tsv", detail=method))


def f(*args):
    item("F10", *args)


RE = "Random effects on Fisher z with DerSimonian–Laird variance and modified Hartung–Knapp intervals."
f(
    "A",
    "cell_meta",
    "Within-donor correlations across cell types. Rows show Vascular inflammatory response and columns show Immediate early inflammatory response. SOCS3 was removed from both. MNP, monocytes and macrophages. Epi, epithelium. Fib, fibroblasts. EC, endothelium. MC, mural cells. Black dots indicate BH q < 0.05. Blank cells lack a test.",
    "Partial Spearman correlations",
    RE
    + " BH across 1,808 distinct pairs of programs and lineages from at least five source groups. One project and tissue per source.",
)
f(
    "B",
    "paired_dots",
    "Standardized residual ranks of the MNP vascular and epithelial immediate early scores across 605 matched donor records from 15 sources and nine tissue labels. The line illustrates the trend. The estimate and q value come from A.",
    "Source-level pooling",
    "Adjusted for both cell fractions and mapped counts plus clinical and batch terms where estimable. P = 4.10 × 10⁻⁷. Samples were analyzed within source.",
)
f(
    "C",
    "branch_tests",
    "Individual genes in the MNP vascular program compared with the 14-gene cytokine component of the immediate early program in the other cell types. Black dots indicate BH q < 0.05.",
    "Gene-level partial correlations",
    RE + " BH across 432 component analyses including covariate extensions.",
)
f(
    "D",
    "branch_tests",
    "MNP vascular scores compared with cytokine and transcription factor (TF) components. In all interval plots, bars give 95% confidence intervals and filled points indicate BH q < 0.05. A difference between arms requires its own test.",
    "Disjoint components",
    "Same family as C. Paired differences by source are reported in branch_difference.tsv.",
)
f(
    "E",
    "bulk_tests",
    "Associations of the two disjoint signatures in bulk tissue. Local includes all nonblood materials. The lung, skin and colon are subsets. Controls follow the source study definitions. Each point pools within-group correlations.",
    "Bulk rank correlations",
    RE
    + " BH across 74 tests. One contrast per source, group, adjustment and partner. At least ten analysis units per group.",
)
f(
    "F",
    "compartment_dx",
    "Diagnosis-specific means on the Fisher z scale, back-transformed to correlations. Each line connects study groups for the same diagnosis. The panel summarizes 42 local and 34 blood sources. Blood and tissue were sampled in separate cohorts. Disease abbreviations are defined in the methods.",
    "Study-level regression",
    "Estimate adjusted for assay and diagnosis with HC3 errors. Difference in Fisher z = 0.433 (95% CI 0.231 to 0.634), BH q = 0.00116 across 18 models.",
)
for k, text in [
    (
        "G",
        "Psoriatic skin at week 12 for brodalumab (Bro, GSE268958) and secukinumab (Sec, GSE201827) and week 4 for ixekizumab (Ixe, GSE178228).",
    ),
    (
        "H",
        "Ulcerative colitis (UC) at week 6 in colon (GSE92415) and Crohn’s disease (CD) at week 8 in ileum (GSE112366).",
    ),
]:
    f(
        k,
        "trial_scores",
        text
        + " Each point gives one participant’s changes in both programs from baseline, in baseline SD units. Lines show descriptive fits by study.",
        "Paired score changes",
        "Individual-level changes in active arms. Statistical analysis in I.",
    )
f(
    "I",
    "trial_corr",
    "Within-trial correlations of paired changes. The pooled estimate includes 202 treated participants in five cohorts. Placebo results are separate. Co-movement also occurred on placebo.",
    "Spearman correlation",
    "Approximate Fisher intervals per arm. BH across 156 correlations. "
    + RE
    + " Pooled BH across 18 meta-analyses in tx_meta.tsv.",
)
f(
    "J",
    "tx_change",
    "Mean paired changes from baseline in treated participants in each study. Each program is scaled to its own pooled baseline SD within a study.",
    "Paired t tests",
    "BH across 60 study, arm and program combinations.",
)
f(
    "K",
    "tx_shifts",
    "Relative shift is the vascular change minus the immediate early change within each participant. Positive values indicate a larger fall or smaller rise in immediate early activity.",
    "Within-person paired t tests",
    "BH across eight arms. These within-arm contrasts do not isolate a drug effect.",
)
f(
    "L",
    "tx_drug",
    "Between-arm differences in changes for each program. The immediate early response fell more with secukinumab than with placebo. The between-arm comparisons of relative shifts did not pass correction.",
    "Welch t tests",
    "BH across nine comparisons of changes, including the within-person difference between programs.",
)
results.append(
    dict(
        figure="F10",
        title="髓系与上皮炎症程序在组织中协同变化，治疗后降幅可不同",
        summary="15 个来源的 605 条供者记录显示，单核及巨噬细胞的 Vascular inflammatory response 与上皮 Immediate early inflammatory response 同步升高（r = 0.386，q = 0.00074）。13 个同时有两类材料的诊断中，局部样本的程序相关均高于血液，来自不同队列。5 个队列 202 名治疗者两项评分的个体内变化相关（r = 0.677，q = 0.0046）。两项银屑病 12 周治疗组的即时早期程序下降更多，溃疡性结肠炎 6 周治疗组方向相反。安慰剂组也可同步，程序间降幅差尚不能归因于药物。",
    )
)


def finish():
    for name, d in [("panels", panels), ("stats", stats), ("results", results)]:
        save(pd.DataFrame(d), name)


def s(*args):
    item("S16", *args)


s(
    "A",
    "lineage_tests",
    "Selected program partners of Immediate early inflammatory response in monocytes and macrophages (MNP), fibroblasts (Fib), endothelium (EC) and epithelium (Epi). The 30 anchor genes were excluded from all partners. Dots mark BH q < 0.05. An empty cell has no estimate.",
    "Within-lineage partial Spearman correlation",
    RE + " BH across 2,803 program and gene tests. At least five source groups per test.",
)
s(
    "B",
    "lineage_tests",
    "Individual gene partners of the same program. The five matrix-associated genes CHI3L1, TIMP3, SPARC, RARRES2 and MMP7 each correlated positively with the immediate early response in epithelium.",
    "Gene-level associations",
    "Same test family as A. Genes were chosen for display after testing. Individual detections in one lineage do not establish differences between lineages.",
)
for k, t in [
    ("C", "Vascular inflammatory response"),
    ("D", "CHI3L1-associated matrix turnover"),
    ("E", "FABP4"),
]:
    s(
        k,
        "lineage_tests",
        "Correlation between Immediate early inflammatory response and "
        + t
        + ". Points and bars show estimates and 95% confidence intervals. Filled points indicate BH q < 0.05. Counts refer to donor records in eligible sources.",
        "Source-specific correlations",
        "Same test family as A. These estimates use all eligible sources for each lineage.",
    )
for k, lab, cmp, n in [
    ("F", "CHI3L1-associated matrix turnover", "endothelium", 224),
    ("G", "FABP4", "monocytes and macrophages", 207),
]:
    s(
        k,
        "matched_lineages",
        "Correlation with "
        + lab
        + " in epithelium and "
        + cmp
        + " within each source. Donors are matched across the two cell types ("
        + str(n)
        + " records in total). Parentheses give the number per source. Lung par. denotes lung parenchyma and Endom. denotes endometrium. The contrast is epithelial minus comparator.",
        "Within-source difference in correlations",
        "Two-sided t test across independent source groups with equal weights. BH across 2,812 direct contrasts in lineage_deltas.tsv. Donor jackknife estimates for the two selected contrasts are reported separately.",
    )
results.append(
    dict(
        figure="S16",
        title="即时早期炎症反应与基质周转的关联在上皮强于内皮",
        summary="即时早期程序与 TNFAIP3、ICAM1 的正相关见于单核及巨噬细胞、成纤维细胞、内皮和上皮。上皮中 CHI3L1 相关基质周转程序与即时早期程序正相关（19 个来源，716 条记录，r = 0.352，q = 0.0017）。在同一批供者中直接比较，11 个来源共 224 条记录均显示上皮的关联强于内皮，平均相关差 0.340，q = 0.0034。上皮中的 CHI3L1、TIMP3、SPARC、RARRES2 和 MMP7 均与即时早期程序正相关。",
    )
)
finish()
