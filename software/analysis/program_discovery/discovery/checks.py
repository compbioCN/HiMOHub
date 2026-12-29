from tissue import *


def s4():
    p = Page("S4", 202)
    a = p.panel("A", (0, 0, 61, 66), "Minimum cell count", (14, 11, 5, 13))
    for j, (pr, c, ix, k) in enumerate(focus):
        h = SX[SX.p.eq(pr) & SX.cluster.eq(c) & (SX.umi <= 10000)]
        if j >= 3:
            h = h[h.dx == "04.03"]
        a.plot(h.dn, h.beta, "-o", c=cols[j])
    a.set(
        xticks=[10, 20, 50, 100],
        xticklabels=["10", "20", "50", "100"],
        xlim=[5, 106],
        ylim=[-0.48, 2.15],
        xlabel="Cells per donor",
        ylabel="Difference (SD)",
    )
    line(a)
    a.set_xticks([10, 50, 100])
    legend(a, list("TMEGA"), cols, "upper center", 3)
    a = p.panel("B", (61, 0, 61, 66), "Minimum counts", (15, 11, 4, 13))
    u = SX[SX.dn.eq(20)].pivot(index=["p", "cluster", "dx"], columns="umi", values="beta").dropna()
    a.scatter(u[10000], u[25000], s=8, c=BLUE, lw=0, alpha=0.6)
    a.plot([-1.7, 2.1], [-1.7, 2.1], "--", color="black", lw=0.65)
    a.set(
        xlabel="10k counts (SD)",
        ylabel="25k counts (SD)",
        xticks=[-1, 0, 1, 2],
        yticks=[-1, 0, 1, 2],
    )
    a = p.panel("C", (122, 0, 61, 66), "SLE share estimates", (17, 11, 5, 13))
    v = (
        A[A.p.eq(blood[0])]
        .pivot(index="cluster", columns="denominator", values="beta")
        .reindex(["T.02", "T.07", "MonoMac.01", "MonoMac.05", "MonoMac.07"])
    )
    for j, k in enumerate(["parent", "all", "RNA"]):
        a.scatter(
            v[["prop", "allprop", "rna"][j]],
            np.arange(len(v)) + 0.21 * j,
            c=[PURPLE, BLUE, RED][j],
            s=15,
        )
    a.axvline(0, 0, 0.757, lw=0.65, c="black", ls=(0, (3, 2)), zorder=-5)
    a.set_yticks(np.arange(5) + 0.21, ["T.02", "T.07", "M.01", "M.05", "M.07"])
    a.set(ylim=(5, -1.8), xticks=[-20, 0, 20], xlabel="Change (pp)")
    simpl(a, ("left",))
    legend(a, ["Parent", "All", "RNA"], [PURPLE, BLUE, RED], "upper center", 2)
    a = p.panel("D", (0, 66, 61, 68), "SLE donor models", (15, 10, 4, 13))
    m = df("models/218acb_blood__01.02__MonoMac.de.tsv.gz")
    t = df("models/218acb_blood__01.02__T.de.tsv.gz")
    e = m.merge(t, on="gene", suffixes=["_M", "_T"])
    e["Both"] = (e["adj.P.Val_M"] < 0.05) & (e["adj.P.Val_T"] < 0.05)
    e["ifn"] = e.gene.isin(sets["shared"].split("|"))
    write(e[["gene", "logFC_T", "logFC_M", "Both", "ifn"]], "viz/voom.tsv")
    for j, sel in enumerate([~e.Both, e.Both, e["ifn"]]):
        h = e[sel]
        a.scatter(
            h.logFC_T,
            h.logFC_M,
            c=[PAL[15], BLUE, RED][j],
            s=[3, 4, 10][j],
            alpha=[0.42, 0.74, 1][j],
            lw=0,
        )
    a.set_xlabel("T cells (log2 FC)")
    a.set_ylabel("Myeloid (log2 FC)")
    line(a, True)
    line(a)
    legend(a, ["Joint", "IFN"], [BLUE, RED], "upper left")
    a = p.panel("E", (61, 66, 61, 68), "Cortical age limits", (17, 10, 5, 13))
    h = df("cortex.tsv")
    h = h[h.cluster == "Microglia"].sort_values(["dx", "age"])
    fit(
        a,
        ["AD all", "≥ 70", "≥ 80", "PD all", "≥ 70", "≥ 80"],
        values(h),
        [TEAL] * 3 + [PURPLE] * 3,
        "CCL3 score (SD)",
    )
    a = p.panel("F", (122, 66, 61, 68), "Blood mixtures", (19, 11, 5, 13))
    m = df("../evaluation/mixture/by_p_lineage.tsv")
    u = df("../evaluation/mixture/by_lineage.tsv")
    for j, k in enumerate(["B", "NK", "MonoMac", "T"]):
        s = m[m.lineage == k].mae
        a.scatter(s * 100, j + np.linspace(-0.17, 0.17, len(s)), color=LINE[k], s=14, lw=0)
        a.plot(u[u.lineage == k].mae * 100, [j], marker="|", ms=12, c="black", mew=1.4)
    a.set(ylim=(3.5, -0.5), xlabel="Absolute error (pp)")
    a.set_yticks(range(4), ["B", "NK", "M", "T"])
    simpl(a, ("left",))
    a.xaxis.set_major_locator(MaxNLocator(4))
    a = p.panel("G", (0, 134, 61, 68), "Cross-lineage signal", (15, 10, 5, 13))
    v = df("coupling.tsv")
    v = v.pivot(index=["p", "dx"], columns="type", values="r")
    c = [BLUE if p.endswith("blood") else TEAL for p, dx in v.index]
    a.scatter(v.top30, v.disjoint, s=21, c=c, lw=0.3, edgecolor="white")
    a.plot([-0.2, 1], [-0.2, 1], "--", color="black", lw=0.65)
    a.set(
        xlabel="All genes (r)",
        ylabel="Disjoint genes (r)",
        xticks=[0, 0.5, 1],
        yticks=[0, 0.5, 1],
        ylim=(-0.32, 1.07),
    )
    legend(a, ["Blood", "Tissue"], [BLUE, TEAL], "upper left")
    a = p.panel("H", (61, 134, 61, 68), "Bulk validation sets", (15, 11, 4, 16))
    r = df("../evaluation/bulk/sensitivity.tsv")
    v = (
        r.assign(eligible=r.n >= 2, support=r.q_two < 0.05)
        .groupby("scenario")[["eligible", "support"]]
        .sum()
        .loc[["any", "all_healthy", "cross"]]
    )
    a.bar(range(3), v.eligible, width=0.63, color=PAL[1])
    a.bar(range(3), v.support, width=0.63, color=PURPLE)
    for i, (ne, ns) in enumerate(v.values):
        a.text(i, ne + 4, str(ne), ha="center")
        a.text(i, ns + 4, str(ns), ha="center")
    a.set_ylim(0, 244)
    a.set_ylabel("Bulk modules")
    a.set_xticks(
        range(3), ["All", "Healthy", "Cross"], rotation=25, ha="right", rotation_mode="anchor"
    )
    legend(a, ["Eligible", "Passed"], [PAL[1], PURPLE], "upper right")
    a = p.panel("I", (122, 134, 61, 68), "Skin OAS2 module", (22, 10, 4, 13))
    v = df("../evaluation/bulk/effects.tsv")
    t = v[(v.module == "0601_Skin_11") & v.split.ne("discovery")].copy()
    t = t.sort_values(["assay", "effect"]).reset_index(drop=True)
    for j, v in t.iterrows():
        c = RED if v.assay == "counts" else BLUE
        a.plot([v.lo, v.hi], [j, j], lw=1, c=c)
        a.plot(v.effect, j, "o", ms=3.1, c=c)
    a.set_yticks([4.5, 11.5], ["Array", "RNA-seq"])
    a.set_ylim(13.6, -0.6)
    a.set_xlabel("Effect (SD)")
    line(a, True)
    simpl(a, ("left",))
    a.xaxis.set_major_locator(MaxNLocator(3))
    details(
        p,
        [
            (
                "Sensitivity",
                "sensitivity.tsv",
                "Program effects across four minimum cell counts in the five discovery strata of Fig. 2B. At ten profiles the minimum library size was 5,000 counts. At higher thresholds it was 10,000. T and M use SLE, E uses CD, G and A use Alzheimer disease.",
            ),
            (
                "Sensitivity",
                "sensitivity.tsv",
                "Contrasts estimable under both count thresholds with at least 20 profiles per donor. Programs are matched to their respective lineages. The diagonal denotes equality.",
            ),
            (
                "SLE blood",
                "abundance.tsv",
                "Case differences in subtype contributions to the parent cell count, the full named cell count and the RNA share of the parent, using the same donor eligibility within each subtype.",
            ),
            (
                "SLE blood",
                "viz/voom.tsv",
                "TMM and limma-voom log2 fold changes for genes tested in both T and monocyte/macrophage models. Joint indicates BH q below 0.05 within both gene tests. Red marks tested genes shared by the two IFN programs regardless of significance.",
            ),
            (
                "Cortical nuclei",
                "cortex.tsv",
                "Joint AD and PD model of the CCL3 microglial program after restricting to older donors. Age and sex remain covariates. Intervals are 95% HC3 estimates.",
            ),
            (
                "Atlas mixtures",
                "../evaluation/mixture/by_p_lineage.tsv",
                "Absolute error in recovered cell shares using a nonnegative reference estimated without the test source. Dots represent seven sources, ticks the pooled mean across 437 donors. The denominator is the four measured lineages.",
            ),
            (
                "Cross-lineage scores",
                "coupling.tsv",
                "Within-study partial correlations before and after removal of 15 shared genes. Each dot represents one comparison. Tissues and blood are distinguished by color.",
            ),
            (
                "Bulk models",
                "../evaluation/bulk/sensitivity.tsv",
                "Numbers of modules with at least two evaluable sources and with directional replication at BH q below 0.05. Healthy requires explicit healthy references and five units per arm for training and testing. Cross requires a different test platform.",
            ),
            (
                "Psoriasis",
                "../evaluation/bulk/effects.tsv",
                "Each held-out study of the OAS2-led psoriasis module is shown with its 95% interval. The training study is excluded. Array and RNA sequencing results use the same weights.",
            ),
        ],
    )


if __name__ == "__main__":
    s4()
