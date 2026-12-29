from design import *

src = pd.read_table("balance_source.tsv")
m = pd.read_table("matched_denominators.tsv")
b = src[src.pair.eq("T.09/T.13") & src.minimum.ge(5)].sort_values("delta", ascending=False).copy()
b = b.merge(
    m[m.cluster.eq("T.09")][["cid", "project", "relative", "total"]].rename(
        columns={"relative": "Treg_pct_T", "total": "Treg_pct_all"}
    ),
    on="cid",
    validate="1:1",
)
b = b.merge(
    m[m.cluster.eq("T.13")][["cid", "relative", "total"]].rename(
        columns={"relative": "MAIT_pct_T", "total": "MAIT_pct_all"}
    ),
    on="cid",
    validate="1:1",
)
write(b, D / "F11_sources.tsv")
d = pd.read_table("tx_pairs_private.tsv")
h = pd.crosstab(d.site, d.status).reset_index()
write(h, D / "F11_sites.tsv")
a = pd.read_table("resolution_private.tsv", dtype={"diagnosis_code": str})
out = pd.DataFrame(
    {
        "diagnosis": a.diagnosis_code.map({"02.01": "CD", "02.02": "UC"}),
        "resolved_fraction": a.fraction,
    }
)
for k in ["balance", "rTreg"]:
    X = np.column_stack([np.ones(len(a)), a.fraction, a.diagnosis_code.eq("02.02"), a[k + "_pre"]])
    v = a[k].values
    bet = np.linalg.lstsq(X, v, rcond=None)[0]
    out[k + "_adjusted_change"] = v - (X[:, 2:] - X[:, 2:].mean(0)) @ bet[2:]
write(out.sample(frac=1, random_state=11), D / "F11_follow_up.tsv")
items = [
    (
        "A",
        "F11_sources",
        "The ratio of FOXP3+ regulatory CD4 T cells (Treg) to SLC4A10+ MAIT-like cells was higher in cases in 15 of 16 study sources. Each dot shows a source-specific shift in the donor log2 ratio. Lines indicate 95% confidence intervals. The pooled analysis includes 409 case and 445 control donor records. RA I, II and III denote the rheumatoid arthritis sources 789ad8, d18736 and GSE309906. PD, periodontitis. CD, Crohn disease. LP, lamina propria. JDM, juvenile dermatomyositis.",
        "Source-level mean difference",
        "balance",
        "Log2 [(Treg count + 0.5)/(MAIT-like count + 0.5)] per donor. Source coefficients use the original estimable program discovery covariates or the unadjusted two-group model for new series, with HC3 intervals. Equal-weight mean across 16 sources, 1.571 log2 units, 95% CI 0.892 to 2.250. Two-sided one-sample t test with BH adjustment over 91 ratios, q = 0.0165. A separate two-sided sign test gave q = 0.0444.",
    ),
    (
        "B",
        "F11_sources",
        "Differences between cases and controls in the proportion of Treg or MAIT-like cells among named T cells. Each row uses the same donors as the corresponding row in A. Proportions measure the balance among captured cells.",
        "Percentage-point differences",
        "proportions",
        "T cell denominator of at least 100 profiles per donor. Baseline cohorts use the program discovery model. Extended cohorts use a difference in means. Each donor contributes once per contrast.",
    ),
    (
        "C",
        "balance",
        "Each point represents a ratio of two annotated T cell populations within the same donor. The red points show the two ratios that passed BH correction, each with a MAIT-like denominator. FGFBP2+ refers to FGFBP2+ cytotoxic CD8 T cells.",
        "Two-sided t tests across sources",
        "balance_source",
        "Both members had to meet the donor abundance criteria. Require at least five donors per arm and six sources per ratio. When contrasts share a source, choose the largest smaller arm, then the largest total, then the contrast key. No treatment, preclinical risk or within-disease comparisons. The screen tested 91 ratios.",
    ),
    (
        "D",
        "paired_diagnosis",
        "Mean standardized effects for the Treg and MAIT-like marker sets and their difference (Diff.) in 16 diagnoses with blood and local bulk expression data. The two compartments generally come from different people. Each score was standardized separately. AAV, ANCA-associated vasculitis. AD, atopic dermatitis. HS, hidradenitis suppurativa. IgAN, IgA nephropathy.",
        "Diagnosis-level paired effects",
        "paired_tests",
        "Average sources within each diagnosis and compartment. Local minus blood differences were 0.531 SD for the MAIT-like set and 0.532 SD for the Treg set, q = 0.020 and 0.039. The marker balance itself had no clear compartment difference, q = 0.332. Nine paired-diagnosis and compartment tests, two-sided with BH correction.",
    ),
    (
        "E",
        "projection_source",
        "Bulk expression effects in 81 blood and 97 local sources, with 6,181 case and 3,431 reference observations. Small points show individual sources. Diamonds indicate equal-weight means and horizontal bars indicate 95% confidence intervals. Positive marker contrasts appeared in 125 of 178 sources. These RNA scores do not directly measure cell proportions.",
        "Two-sided t tests of source contrasts",
        "projection_summary",
        "Six Treg markers were FOXP3, RTKN2, CTLA4, IL2RA, IKZF2 and TIGIT. Six MAIT-like markers were SLC4A10, NCR3, TRAV1-2, IL18RAP, RORC and KLRB1. Require at least four measured genes per set. Average standardized gene values within each set and calculate their difference. Scale by its observed standard deviation. Fit the original paired or adjusted study design. Retain one contrast per source, selected by the smaller arm, then total sample size. Apply BH correction across nine source-level tests.",
    ),
    (
        "F",
        "F11_sites",
        "In GSE282122, 30 of 53 initially inflamed intestinal sites were classified as non-inflamed at follow-up during anti-TNF treatment. Each site was sampled before and after treatment in the same individual. Ascending and descending refer to the colon.",
        "Matched biopsy counts",
        "F11_sites",
        "The parent analysis matched 79 biopsy pairs from 32 individuals across seven disease and site combinations. Follow-up of initially inflamed sites included 30 individuals and 53 site pairs.",
    ),
    (
        "G",
        "F11_follow_up",
        "Adjusted change in the Treg to MAIT-like log2 ratio versus the fraction of initially inflamed sites that became non-inflamed. CD and UC denote Crohn disease and ulcerative colitis. Points show donors with slight horizontal jitter. The black line is the fitted mean.",
        "Donor-level regression with HC3 intervals",
        "resolution",
        "Average matched-site changes within each person. Regress each change on the proportion of sites that changed to non-inflamed, diagnosis and the baseline value. Plotted outcomes are centered at the sample means of baseline and diagnosis. The fitted difference between 100% and 0% was −1.30 log2 units, 95% CI −2.31 to −0.30. Two-sided t test with HC3 standard errors and BH correction across three measures, q = 0.0196. Across all 32 individuals the overall paired ratio change was −0.268, q = 0.467.",
    ),
    (
        "H",
        "F11_follow_up",
        "In the same 30 donors, the Treg fraction among T cells fell more in people with a larger fraction of sites that became non-inflamed. Changes occurred during treatment and do not establish that treatment caused this association.",
        "Donor-level regression with HC3 intervals",
        "resolution",
        "Estimated difference in percentage-point change between 100% and 0% resolution was −10.28, 95% CI −14.84 to −5.72, q = 0.000263. The corresponding difference for the MAIT-like fraction was −0.20 percentage points, q = 0.154. Scores, fractions and tissue status come from the same visits.",
    ),
]

followup = "Three additional comparisons used donor labels recovered from GEO sample titles after the atlas screen. In GSE213849, sorted CD3+ skin T cells from people with prurigo nodularis showed a lower Treg to MAIT-like ratio than controls (6 versus 5, −2.89 log2 units, 95% CI −4.96 to −0.82, q = 0.035). Atopic dermatitis in the same study (5 versus 5, −0.68, q = 0.496) and peripheral blood in progressive non-segmental vitiligo in GSE231794 (5 versus 3, −0.40, q = 0.496) did not reproduce the increase. These follow-up tests used the same count offset, a two-sided Welch test and separate BH correction across three contrasts. The atopic dermatitis contrast had sparse MAIT-like counts, and the vitiligo series had only three controls."
items[-1] = (*items[-1][:-1], items[-1][-1] + " " + followup)


def filepath(k):
    return "differential/" + k + ".tsv"


write(
    pd.DataFrame(
        [dict(figure="F11", panel="F11" + i, data=filepath(d), legend=l) for i, d, l, *_ in items]
    ),
    D / "panels.tsv",
)
write(
    pd.DataFrame(
        [dict(panel="F11" + i, test=m, data=filepath(t), detail=s) for i, d, l, m, t, s in items]
    ),
    D / "stats.tsv",
)
title = "Treg and MAIT-like cell balance across inflammatory diseases and during intestinal inflammation resolution"
desc = "在 91 种供者内 T 细胞亚群比值中，FOXP3+ 调节性 CD4 T 细胞与 SLC4A10+ MAIT 样细胞的比值关联最强。16 个来源中有 15 个病例组更高，平均差 1.57 log2 单位，q = 0.0165。178 个 bulk 来源有 125 个显示对应的标志基因组合差值升高，平均差 0.300 SD，q = 1.06 × 10⁻⁷。GSE282122 中 30 人有 53 对基线炎症肠段，30 个肠段随访转为非炎症。校正诊断和基线后，全部转为非炎症和全部持续炎症之间的比值变化差异为 −1.30 log2 单位，q = 0.0196。32 人整体的治疗前后比值变化未达到显著性，支持这一平衡与局部炎症变化的关联。补充检索的 GSE213849 分选皮肤 T 细胞中，结节性痒疹患者的比值反向降低（6 例与 5 例，−2.89 log2 单位，q = 0.035）。该队列的特应性皮炎比较和 GSE231794 的白癜风比较均未复现升高。"
write(
    pd.DataFrame(
        [
            dict(
                figure="F11",
                title="调节性 T 细胞与 MAIT 样细胞的平衡在多种炎症中偏移，并随肠段炎症消退而变化",
                summary=desc,
                question="哪些 T 细胞亚群的相对变化跨疾病重复出现，并随局部炎症消退而改变？",
                english_title=title,
            )
        ]
    ),
    D / "results.tsv",
)
(D / "F11_legend.md").write_text(
    "# "
    + title
    + "\n\n"
    + desc
    + "\n\n"
    + "\n\n".join("**" + i + "** " + l + " " + s for i, d, l, m, t, s in items)
    + "\n"
)
