from genetic import *


def detail():
    p = Sheet("S6", height=246)
    a = p.ax(
        "A",
        (0, 0, 72, 69),
        "IBD regulatory contexts",
        (19, 9, 13, 18),
        "genes80",
        CONF,
        "Twelve genes supported across the most annotated cell classes under strict filters in the IBD main model. The color encodes the maximum H4 per class. Blank tiles have no strict hit. Strict criteria are specified in Figure 5A.",
    )
    x = load("genes80").query(
        'model=="main" and trait=="IBD" and strict_support==1 and cell_class!="unannotated"'
    )
    ids = x.groupby("gene").cell_class.nunique().nlargest(12).index
    t = x.pivot_table("h4", "gene", "cell_class", aggfunc="max").loc[ids]
    heat(
        a,
        t,
        ["B", "Colon", "Enter.", "Mes.", "Myel.", "Plasma", "Secr.", "Stem", "T"],
        ids,
        1,
        POS,
        m=0.8,
        rot=58,
    )
    a = p.ax(
        "B",
        (72, 0, 59, 69),
        "Chr5 at 132397705",
        (21, 9, 13, 18),
        "chr5_locus",
        CONF,
        "Maximum H4 by cell class for three genes at one IBD lead. ID is ENSG00000283782. All 13 supporting contexts implicate only one gene each. In different epithelial contexts, both P4HA2 and SLC22A5 reach H4 ≥ 0.8.",
    )
    t = (
        load("chr5_locus")
        .query("trait=='IBD' and cell_class!='unannotated'")
        .pivot_table(index="cell_class", columns="ensembl", values="h4", aggfunc="max")
    )
    heat(
        a,
        t,
        ["P4HA2", "SLC22A5", "ID"],
        t.index.str.replace("Colonocyte", "Colon").str.replace("Mesenchymal", "Mesench."),
        1,
        POS,
        rot=53,
    )
    a = p.ax(
        "C",
        (131, 0, 52, 69),
        "GWAS and eQTL",
        (13, 14, 4, 13),
        "gwas_family",
        CONF,
        "Annotated IBD contexts for the nine atlas-family genes with H4 ≥ 0.8 from Figure 5A. Red points meet strict criteria. The dotted line marks the GWAS threshold of 5 × 10⁻⁸. This comparison does not infer the direction of gene regulation.",
    )
    v = load("gwas_family").drop_duplicates(["context", "gene"])
    for i, c in enumerate([PAL[15], RED]):
        z = v[v.strict_support == i]
        dots(a, z.h4, -np.log10(z.gwas_p), c, 20)
    a.set(xlim=(0.79, 1.01), ylim=(0, 34), xlabel="H4", ylabel="GWAS −log10 P")
    a.axhline(-np.log10(5e-8), color=INK, ls=":", lw=0.75)
    a.text(0.842, 29, "GSDMA")
    a.text(0.904, 15, "NUPR1")
    a.text(0.843, 9.7, "ATP8B2")
    key(a, [("H4", PAL[15]), ("Strict", RED)])
    joint = load("atac_joint").query("window==2000")
    for j, n in enumerate(["MonoMac", "T"]):
        a = p.ax(
            "DE"[j],
            (j * 47, 69, 47, 54),
            ["Myeloid ATAC", "T cell ATAC"][j],
            (13, 9, 4, 12),
            "atac_joint accessibility_test atac_correlation",
            ATAC,
            "Mean log2(CPM + 1) RNA and TSS-linked ATAC abundance among genes with a peak in every eligible library within this lineage. Counts are summed across high-confidence atlas cells per library. GSE277496 includes three CD cases and two controls. GSE280714 has three CD T cell libraries. Color shows point density. The P value tests 2 kb RNA–ATAC correlations against zero across libraries using the exact signed-rank test. The displayed rho is computed on genes shared across libraries.",
        )
        d = joint[joint.lineage == n]
        r = d[d.groupby("gene")["sample"].transform("size") == d["sample"].nunique()]
        t = r.groupby("gene")[["ATAC_log", "RNA_log"]].mean()
        density(a, t.RNA_log, t.ATAC_log, 30)
        cv(a, st.spearmanr(t.RNA_log, t.ATAC_log).statistic, "ρ = ")
        a.text(0.03, 0.82, ["P = 0.0625", "P = 0.25"][j], va="top", transform=a.transAxes)
        a.set(ylabel="log2 ATAC", xlabel="log2 RNA", ylim=(-0.1, 14))
    a = p.ax(
        "F",
        (94, 69, 46, 54),
        "Windows",
        (14, 14, 4, 12),
        "atac_correlation accessibility_test",
        ATAC,
        "Gene-wise Spearman correlations as a function of the maximum distance between the peak midpoint and the nearest TSS. Each line represents a library. The two studies differ in lineage and platform. Exact signed-rank tests comparing 0.5 and 5 kb yield P = 0.0625 for MNPs and 0.25 for T cells, giving BH q = 0.125 and 0.25 across ten tests.",
    )
    for k, c in [("T", PURPLE), ("MonoMac", TEAL)]:
        z = (
            load("atac_correlation")
            .query("lineage==@k")
            .pivot(index="window", columns="sample", values="rho")
        )
        a.plot(np.arange(4), z.values, color=c, lw=1, marker="o")
    a.set_xticks(range(4), [".5", "1", "2", "5"])
    a.set_xlabel("Window (kb)")
    a.set_ylabel("Spearman ρ")
    key(a, [("T", PURPLE), ("MNP", TEAL)])
    a = p.ax(
        "G",
        (140, 69, 43, 54),
        "Histones",
        (13, 14, 4, 12),
        "peak_overlap",
        CHIP,
        "Number of genes with promoter marks overlapping constitutively accessible promoters at a 2 kb TSS window. Open bars give 95% permutation intervals in 2,000 block-preserving randomizations. K4 and K27 indicate H3K4me3 and H3K27me3.",
    )
    z = load("peak_overlap").query("window==2000")
    y = np.arange(2)
    a.vlines(y, z.lo / 1000, z.hi / 1000, color=INK, lw=2.5)
    dots(a, y, z.obs / 1000, RED, 25)
    dots(a, y, z.expected / 1000, BLUE, 18)
    a.text(0.06, 0.57, "P = 1", transform=a.transAxes)
    a.set_xticks(y, ["K27", "K4"])
    a.set_xlim(-0.52, 1.52)
    a.set_ylabel("Genes (×1,000)")
    a.set_ylim(0, 8)
    key(a, [("Null", BLUE), ("Data", RED)], x=0.4)
    a = p.ax(
        "H",
        (0, 123, 59, 58),
        "CpG region",
        (21, 15, 5, 12),
        "methyl_region gingiva_methylation",
        METH,
        "Replicated probes by source annotation under the conjunction test in Figure 5G. TSS, body or other, and unassigned are mutually exclusive. Multiple probes can map to one gene.",
    )
    cpgplot(a, "methyl_region")
    a = p.ax(
        "I",
        (59, 123, 62, 58),
        "CpG and RNA",
        (14, 9, 4, 12),
        "gingiva_matched",
        METH,
        "For 28 selected CpG–gene pairs, methylation differences in GSE267170 and partial correlations across 36 matched gingival samples. The GSE173081 selection cohort overlaps the paired RNA cohort. Blue and red indicate negative and positive correlations, respectively.",
    )
    v = load("gingiva_matched")
    div0(a)
    dots(a, v.GSE267170_beta, v.partial_r, np.where(v.partial_r < 0, BLUE, RED), 15)
    a.set(xlabel="Δ methylation β", ylabel="Partial r", xlim=(-0.5, 0.48), ylim=(-0.91, 0.91))
    for g, xy in [("MZB1", (0.06, -0.48)), ("MYO1G", (-0.44, -0.25)), ("SPTLC3", (-0.45, 0.28))]:
        w = v[v.gene == g].iloc[0]
        a.annotate(
            g, (w.GSE267170_beta, w.partial_r), xytext=xy, arrowprops=dict(arrowstyle="-", lw=0.6)
        )
    a = p.ax(
        "J",
        (121, 123, 62, 58),
        "RNA associations",
        (23, 9, 4, 12),
        "partial_retest matched_recheck",
        "GSE173081 and GSE173078",
        "Eight strongest base associations by absolute partial correlation, one CpG per gene. Dots with 95% Fisher intervals condition on disease status, age, sex and batch. Intervals are descriptive after selection.",
    )
    v = load("partial_retest").query('model=="base"').copy()
    v["abs"] = abs(v.r)
    v = v.sort_values("abs", ascending=False).drop_duplicates("gene").iloc[:8]
    y = np.arange(8)[::-1]
    forest(a, y, v, np.where(v.r < 0, BLUE, RED), "r")
    div0(a, "x")
    a.set_yticks(y, v.gene)
    a.set_xlabel("Partial r")
    a.set_xticks([-1, 0, 1])
    a = p.ax(
        "K",
        (0, 181, 80, 65),
        "Candidate expression",
        (24, 9, 13, 16),
        "gingiva_26 matched_recheck",
        "CELLxGENE 9fcb0b73",
        "Cellular profiles of the ten strongest RNA associations in the matched study with a gene in the atlas. Color gives mean donor log2(CPM + 1) after requiring 20 cells and 10,000 counts per donor lineage.",
    )
    t = load("gingiva_26").set_index("lineage")
    z = load("gingiva_matched")
    genes = z[z.gene.isin(t.columns)].gene.unique()[:10]
    t = t[genes].T[
        [
            "B",
            "Plasma",
            "T",
            "DC",
            "MonoMac",
            "NK",
            "Mast",
            "Epithelial",
            "Endothelial",
            "Fibroblast",
        ]
    ]
    heat(
        a,
        t,
        ["B", "PC", "T", "DC", "MNP", "NK", "Mast", "Epi", "Endo", "Fibro"],
        genes,
        14,
        POS,
        rot=52,
    )
    a = p.ax(
        "L",
        (80, 181, 62, 65),
        "Lineage adjustment",
        (24, 9, 13, 16),
        "partial_retest matched_recheck",
        "GSE173081 and GSE173078",
        "Partial correlations for the genes in K. Each gene is represented by the probe with lowest matched RNA q. Sequential models adjust for a plasma signature, four immune signatures, or all estimable lineage signatures. These scores combine cellular abundance and cell state.",
    )
    v = (
        load("partial_retest")
        .pivot(index=["probe", "gene"], columns="model", values="r")
        .reset_index()
    )
    v = v.set_index("probe").loc[z.drop_duplicates("gene").set_index("gene").loc[genes].probe]
    heat(
        a, v[["base", "Plasma", "immune", "all"]], ["Base", "PC", "Immune", "All"], genes, 1, rot=51
    )
    a = p.ax(
        "M",
        (142, 181, 41, 65),
        "MZB1",
        (13, 12, 4, 12),
        "mz_partial cpg_proxy",
        "GSE173081 and GSE173078",
        "Plasma proxy and methylation at cg18297349. The rank correlation within diagnosis was −0.632, P = 0.00016 from 49,999 permutations stratified by diagnosis. Each point is a gingival sample, colored by health, gingivitis or periodontitis.",
    )
    v = load("mz_partial").query("model=='base'")
    for arm, c in [("control", BLUE), ("gingivitis", GOLD), ("case", RED)]:
        z = v[v.arm == arm]
        dots(a, z.plasma, z.raw_cpg, c, 14)
    a.text(0.97, 0.98, "ρ = −0.63", va="top", ha="right", transform=a.transAxes)
    a.set(xlabel="PC score", ylabel="CpG signal")
    key(a, [("HC", BLUE), ("GI", GOLD), ("PD", RED)], x=0.39, ncol=3, space=0.37)
    note(p, "A", "H4 ≥ 0.8")
    note(p, "B", "H4")
    note(p, "F", "q ≥ 0.125")
    note(p, "G", "K4 P < .001")
    note(p, "H", "q < 0.05")
    note(p, "I", "q < 0.05")
    note(p, "J", "q < 0.05")
    note(p, "M", "P < 0.001")
    p.save()


if __name__ == "__main__":
    detail()
