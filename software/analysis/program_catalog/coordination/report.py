from prepare import *

r = []


def put(panel, data, legend, test, stats, detail):
    r.append(
        dict(
            figure="F10",
            panel="F10" + panel,
            data=f"coordination/{data}.tsv",
            legend=legend,
            test=test,
            stats=f"coordination/{stats}.tsv",
            detail=detail,
        )
    )


put(
    "A",
    "meta",
    "Adjusted correlations of program scores across lineages in the same donors. M denotes monocytes and macrophages, E epithelial cells and DC dendritic cells. Color shows the average of reciprocal gene splits. White circles mark q < 0.05. Empty cells lack five eligible source groups. Only programs and pairs with at least one such association are shown.",
    "Two reciprocal disjoint gene splits with random effects",
    "independent_sources",
    "Both orientations must agree in sign. BH correction uses the larger two-sided P across the two orientations for each of 487 tests. Models use modified Hartung–Knapp intervals.",
)
for p, key, genes0 in [("B", "PF001", "CXCL8 and EGR1"), ("C", "PF004", "IFI44L and IFIT3")]:
    name = cats.loc[key, "name"]
    put(
        p,
        "meta",
        name
        + " includes "
        + genes0
        + ". Edges indicate associations that survived the screen in A. Width increases with the adjusted correlation. Empty nodes have no such edges.",
        "Reciprocal disjoint scores",
        "independent_sources",
        "Same test family as A. One tissue and project per source for each comparison. The largest eligible donor set was retained.",
    )
put(
    "D",
    "mean_coordination",
    "Average coordination of epithelial cells, monocytes and macrophages, and T cells within each source. Three nonoverlapping gene sets were rotated across lineages in all six possible assignments. Eight of the 25 programs tested had q < 0.05. Points show equal-source means with 95% confidence intervals.",
    "Two-sided one-sample t test across source means",
    "triple_source",
    "BH correction covers 25 programs. The mean summarizes three edges. It does not establish significance of every edge separately.",
)
put(
    "E",
    "triple_source",
    "Immediate early inflammatory response across five sources. Each row gives tissue and donor count. Color shows the average partial correlation across disjoint gene assignments.",
    "Source-average correlation test",
    "mean_coordination",
    "For 432 donor records in five sources the mean was 0.350, 95% CI 0.275 to 0.425. The q value is from panel D.",
)
put(
    "F",
    "residuals",
    "One orientation of the immediate early inflammatory response score. Each point is a donor in the same five sources as E. Both rank scores were adjusted within source for clinical and technical variables, cellular stress and interferon response. The pooled line illustrates the association.",
    "Random effects on correlations averaged over reciprocal splits",
    "components",
    "The two-split estimate is r = 0.380, 95% CI 0.239 to 0.505, q = 0.0083. The plotted orientation illustrates the paired observations. Inference uses the source estimates.",
)
put(
    "G",
    "balanced_gene_mean",
    "The immediate early inflammatory response contains nine early transcription factors and 14 cytokines or chemokines. Expression is the mean of donor log2(CPM + 1) values, averaged with equal weight across sources measuring each gene. Seven other genes are omitted from this functional comparison.",
    "Descriptive expression",
    "gene_levels",
    "No hypothesis test. Source means are calculated for each gene and lineage.",
)
put(
    "H",
    "components",
    "The two functional groups were scored separately using reciprocal disjoint gene sets. Models also included the interferon response and a stress score stripped of shared genes. Points show correlations with 95% confidence intervals. M denotes monocytes and macrophages.",
    "Random effects with modified Hartung–Knapp uncertainty",
    "components_source",
    "BH adjustment covers 18 tests, comprising three score definitions, three edges and two covariate sets. Five sources each contributed fully matched epithelial, myeloid and T cell measurements.",
)
put(
    "I",
    "arm_contrast_sources",
    "Within each source, we compared the mean correlation of the same functional group across lineages with that of different functional groups across lineages. Scores used disjoint genes in both cases. Gut and lung sources are colored as in F.",
    "Two-sided paired t test across five sources",
    "arm_contrast",
    "The adjusted within-group minus between-group contrast was 0.202, 95% CI 0.140 to 0.265. BH correction covers the two covariate models.",
)
put(
    "J",
    "gene_null",
    "The vertical line indicates the observed within-group minus between-group contrast. The histogram shows 9,999 reallocations of the 23 genes into groups of the same sizes. Donors, clinical covariates and source weights were held fixed.",
    "One-sided Monte Carlo test for greater within-group similarity",
    "gene_null_test",
    "The upper-tail P value includes the observed arrangement. This tests functional grouping conditional on the selected program and sources.",
)
a = pd.DataFrame(r)
save(a[["figure", "panel", "data", "legend"]], "panels")
save(a[["panel", "test", "stats", "detail"]].rename(columns={"stats": "data"}), "stats")
save(
    pd.DataFrame(
        [
            dict(
                figure="F10",
                title="肠与肺的上皮和免疫细胞按功能组同步变化",
                summary="Immediate early inflammatory response 与 Interferon response 均连接 B、T、NK 和单核巨噬细胞。前者还连接上皮与 T 细胞、上皮与单核巨噬细胞。肠与肺 5 个来源的 432 条供者记录中，三类细胞的平均偏相关为 0.350，q = 0.0051。调整干扰素及应激后，跨细胞的同组相关均值为 0.299，转录因子与细胞因子的交叉相关为 0.097。来源配对差为 0.202，95% CI 0.140 至 0.265，q = 0.0017，基因分组置换 P = 0.0001。",
            )
        ]
    ),
    "results",
)
