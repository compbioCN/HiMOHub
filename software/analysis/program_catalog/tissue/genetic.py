from common import *

CONF = "IBDverse colocalizations"
METH = "GSE173081 and GSE267170"
ATAC = "GSE277496 and GSE280714"
CHIP = "GSE294235"
h4 = "H4 is the posterior probability of a shared association signal under the source model. "
cn = "Each unit contributes only reference atlas high-confidence named cells passing joint QC. Barcodes were checked against the original joint count matrix. "


def cpgplot(a, variable):
    t = load(variable)
    note = "island" if variable == "methyl_island" else "region"
    labels = t[note].replace(
        {
            "N_Shore": "N shore",
            "N_Shelf": "N shelf",
            "S_Shore": "S shore",
            "S_Shelf": "S shelf",
            "No annotation": "Other",
            "body_other": "Body",
        }
    )
    yy = np.arange(len(t))[::-1]
    a.barh(yy, -t.down, color=BLUE, height=0.65)
    a.barh(yy, t.up, color=RED, height=0.65)
    a.set_yticks(yy, labels)
    a.set_xlabel("CpGs")
    div0(a, "x")
    a.set_xticks([-500, 0, 500], ["500", "0", "500"])
    key(a, [("Loss", BLUE), ("Gain", RED)], x=0.4, y=1)


def main():
    p = Sheet("F5", height=246)
    a = p.ax(
        "A",
        (0, 0, 68, 60),
        "IBD colocalization",
        (18, 9, 12, 18),
        "gwas_family families genes80",
        CONF,
        "Genes from 37 multi-source atlas families with main-model IBD H4 ≥ 0.8 in an annotated cell class. Symbols mark the maximum per class. Triangles additionally require GWAS P < 5 × 10⁻⁸, eQTL q < 0.05 and agreement with the source QTL lead. "
        + h4
        + "These are individual genes. No family-wide enrichment survived coverage matching and BH adjustment.",
    )
    t = load("gwas_family").drop_duplicates(["gene", "context"]).copy()
    order = ["ATP8B2", "CCL20", "IGLL5", "GSDMA", "NUPR1", "NXPE4", "GPR153", "CA2", "CKB"]
    cols = ["T", "B", "Plasma", "Secretory", "Colonocyte", "Enterocyte", "Stem"]
    x = t.cell_class.map({k: i for i, k in enumerate(cols)})
    y = t.gene.map({k: i for i, k in enumerate(reversed(order))})
    for i, mark in enumerate(["o", "^"]):
        mask = t.strict_support == i
        v = t[mask].sort_values("h4")
        im = a.scatter(
            x[v.index],
            y[v.index],
            c=v.h4,
            s=30,
            marker=mark,
            cmap="viridis_r",
            vmin=0.8,
            vmax=1,
            edgecolor="black",
            lw=0.3,
        )
    a.set_xticks(
        range(7), ["T", "B", "Plasma", "Secr.", "Colon", "Enter.", "Stem"], rotation=55, ha="right"
    )
    a.set_yticks(range(9), order[::-1])
    a.set(xlim=(-0.5, 6.5), ylim=(-0.5, 8.5))
    a.tick_params(length=0, pad=2)
    a.set_axisbelow(True)
    a.grid(color=LIGHT, lw=0.5)
    for sp in a.spines.values():
        sp.set_visible(False)
    bar(a, im, [0.8, 0.9, 1])
    a = p.ax(
        "B",
        (68, 0, 60, 60),
        "Tissue effects",
        (17, 9, 12, 16),
        "ibd_genes_joint ibd_genes gwas_family",
        "18 GEO projects",
        "Average standardized effects in Crohn’s disease (CD) or ulcerative colitis (UC) compared with study controls. Columns indicate colon (C) and ileum (I). Color indicates BH q < 0.05 over 35 two-source replication tests across nine atlas-linked genes in A. White cells lack a significant replicated effect or have insufficient independent studies. In CD ileum NUPR1 was elevated (+0.69 SD, q = 0.0239). These are tissue expression contrasts, separate from colocalization.",
    )
    zz = load("ibd_genes_joint")
    order2 = [(2.01, "Colon"), (2.01, "Ileum"), (2.02, "Colon"), (2.02, "Ileum")]
    val, q = [
        zz.pivot(index="family", columns=["dx", "site"], values=g).reindex(
            index=order, columns=pd.MultiIndex.from_tuples(order2)
        )
        for g in ["mean", "q"]
    ]
    heat(a, val.where(q < 0.05), ["CD C", "CD I", "UC C", "UC I"], order, 1.2, rot=42)

    a = p.ax(
        "C",
        (128, 0, 55, 60),
        "CD CA2",
        (14, 14, 4, 12),
        "ibd_opposing ibd_genes_joint ibd_genes",
        "GSE48634, GSE112366, GSE75214, GSE126124, GSE115390, GSE230524, GSE66407, GSE6731 and GSE233900",
        "CA2 decreases in CD colon (seven source groups, −0.894 SD, q = 0.000353) and increases in ileum (five groups, +0.815 SD, q = 0.0000145). Vertical bars are study-specific 95% HC3 intervals. Lines join sites within a source, without assuming paired patients. For each of 17 eligible gene and disease combinations we used the larger two-source P, assigning 1 unless signs opposed, followed by BH. CA2 meets H4 ≥ 0.8 but falls below strict GWAS support. This tests replicated opposite changes in tissue expression and does not estimate an eQTL effect.",
    )
    z = load("ibd_genes").query('family=="CA2" and in_model and dx==2.01')
    u = z.groupby("block").size().sort_values(ascending=False).index
    for j, (site, c) in enumerate([("Colon", BLUE), ("Ileum", RED)]):
        t = z[z.site == site].set_index("block").reindex(u)
        xx = np.arange(1, len(u) + 1) + (2 * j - 1) * 0.18
        a.vlines(xx, t.lo, t.hi, color=c, lw=1)
        dots(a, xx, t.effect, c, 16)
    for i, g in enumerate(u):
        v = z[z.block == g].sort_values("site")
        if len(v) == 2:
            a.plot([i + 0.82, i + 1.18], v.effect, color=INK, lw=0.6)
    div0(a, "y")
    a.set_xticks([1, 3, 5, 7, 9])
    a.set_xlabel("Source")
    a.set_ylabel("CD effect (SD)")
    key(a, [("Colon", BLUE), ("Ileum", RED)], x=0.42, y=1.02)
    a = p.ax(
        "D",
        (0, 60, 68, 55),
        "Chr17 at 39887396",
        (19, 9, 14, 15),
        "genes80",
        CONF,
        "Five genes sharing a GWAS lead (chr17:39887396:C:T) in IBD. Maximum H4 ≥ 0.8 in each annotated cell class is shown. Blank entries lack a high posterior result. MUC2+ SPINK4++ ileal goblet cells support both GSDMA and GSDMB, with H4 of 0.817 and 0.932. The two genes cannot be resolved by this evidence alone.",
    )
    t = (
        load("genes80")
        .query(
            'model=="main" and trait=="IBD" and gwas_lead=="chr17:39887396:C:T" and cell_class!="unannotated"'
        )
        .pivot_table("h4", "gene", "cell_class", aggfunc="max")
    )
    assert t.columns.tolist() == ["B", "Colonocyte", "Enterocyte", "Secretory", "Stem", "T"]
    heat(
        a, t, ["B", "Colon", "Enter.", "Secr.", "Stem", "T"], t.index, 1, POS, m=0.75, rot=40, nt=2
    )
    a = p.ax(
        "E",
        (68, 60, 58, 55),
        "Promoter marks",
        (15, 15, 4, 12),
        "peak_overlap",
        CHIP + " and GSE277496",
        "Genes with promoter peaks across five CD study ATAC libraries were compared with histone marks in rheumatoid arthritis. Ratios use 2,000 shuffles preserving 5 Mb blocks. At 2 kb, H3K4me3 overlapped 7,296 accessible genes against 5,099 expected (upper-tail P = 0.00050). These tests measure promoter overlap across studies.",
    )
    t = load("peak_overlap")
    for g, c in [("H3K4me3", RED), ("H3K27me3", PURPLE)]:
        z = t.query("mark==@g").sort_values("window")
        a.plot(np.arange(4), z.obs / z.expected, color=c, marker="o", ms=4)
    a.text(0.54, 0.69, "P = 0.0005", transform=a.transAxes, ha="center")
    a.text(0.52, 0.36, "P = 1.00", transform=a.transAxes, ha="center")
    a.set_xticks(range(4), ["0.5", "1", "2", "5"])
    a.set_xlabel("TSS distance (kb)")
    a.set_ylabel("Observed / expected")
    a.set_ylim(0.25, 1.65)
    a.axhline(1, c=INK, lw=0.75, ls="--")
    key(a, [("H3K4me3", RED), ("H3K27me3", PURPLE)], 0.40, 1.015, space=0.4)
    a = p.ax(
        "F",
        (126, 60, 57, 55),
        "CpG context",
        (20, 14, 4, 12),
        "methyl_island gingiva_methylation",
        METH,
        "Replicated methylation differences in periodontitis versus health by CpG context. CpG islands contain 868 gains and 88 losses. Other indicates probes with no island annotation. Counts describe correlated probes, without treating nearby CpGs as independent.",
    )
    cpgplot(a, "methyl_island")
    a = p.ax(
        "G",
        (0, 115, 56, 64),
        "Gingival CpGs",
        (15, 11, 5, 13),
        "gingiva_methylation matched_recheck",
        METH,
        "Periodontitis versus health for 342,119 shared autosomal probes. A same-direction conjunction test used the larger P value and assigned 1 to opposite signs. Blue and red indicate 2,771 probes with BH q below 0.05. The axes retain different source scales. Of these, 28 probes mapped to 26 genes with an adjusted RNA association in 36 matched samples. GSE173081 is shared by both analyses.",
    )
    t = load("gingiva_methylation")
    x, y = t.effect_173081, t.effect_267170
    a.scatter(x, y, s=0.19, color=PAL[15], alpha=0.28, lw=0, rasterized=True)
    for use, c in [(x < 0, BLUE), (x > 0, RED)]:
        z = use & (t.q < 0.05)
        a.scatter(x[z], y[z], color=c, s=1.35, alpha=0.72, lw=0, rasterized=True)
    div0(a)
    a.set(
        xlabel="Δ signal (GSE173081)",
        ylabel="Δ β (GSE267170)",
        xlim=(-2.7, 2.1),
        ylim=(-0.61, 0.61),
    )
    a.set_xticks([-2, -1, 0, 1, 2])
    a.text(0.04, 0.96, "2,771 hits", ha="left", va="top", transform=a.transAxes)
    a = p.ax(
        "H",
        (56, 115, 76, 64),
        "MZB1 and cg18297349",
        (14, 18, 41, 13),
        "mz_partial partial_retest oral_sets projected_36 matched_recheck",
        "GSE173081 and GSE173078",
        "Methylation and MZB1 RNA residuals from 12 each of healthy controls (HC), gingivitis (GI) and periodontitis (PD). The base model adjusts for diagnosis, age, sex and batch. The second model adds an atlas-derived plasma expression proxy using 13 detectable features out of 15. The two plots share axis scales. Partial r changes from −0.69 to −0.16. Lines are least-squares fits.",
    )
    for i, (ax, model, lab) in enumerate(
        [(a, "base", "Base"), (p.sub((107, 133, 22, 33)), "Plasma", "+ plasma")]
    ):
        z = load("mz_partial").query("model==@model")
        for k, c in [("control", BLUE), ("gingivitis", GOLD), ("case", RED)]:
            y = z[z.arm == k]
            dots(ax, y.cpg, y.rna, c, 14)
        x = np.array([z.cpg.min(), z.cpg.max()])
        ax.plot(x, np.polyval(np.polyfit(z.cpg, z.rna, 1), x), lw=1.05, c=INK)
        ax.set(xlim=(-0.74, 0.69), ylim=(-5.35, 6.4))
        ax.set_xticks([-0.5, 0, 0.5], ["−.5", "0", ".5"])
        ax.set_yticks([-4, -2, 0, 2, 4])
        ax.text(0.5, 1.015, lab, transform=ax.transAxes, ha="center", va="bottom")
        if not i:
            ax.set_ylabel("RNA residual")
        ax.text(
            0.5,
            0.02 if i else 0.97,
            "r = −0.16\nP = 0.39" if i else "r = −0.69\nP < 0.001",
            ha="center",
            va="bottom" if i else "top",
            transform=ax.transAxes,
        )
    key(a, [("HC", BLUE), ("GI", GOLD), ("PD", RED)], x=1.3, y=1.15, ncol=3)
    a.set_xlabel("Methylation residual")
    a.xaxis.set_label_coords(1.34, -0.18)
    a = p.ax(
        "I",
        (132, 115, 51, 64),
        "28 CpG pairs",
        (13, 11, 4, 13),
        "partial_retest matched_recheck",
        "GSE173081, GSE173078 and GSE267170",
        "Partial correlations for 28 selected CpG–gene pairs, before and after including the plasma expression proxy. The q threshold applies to the selected baseline RNA associations in matched samples. The diagonal indicates no change. Proxy adjustment is a sensitivity analysis of tissue composition and shared cell state.",
    )
    t = (
        load("partial_retest")
        .pivot(index=["probe", "gene"], columns="model", values="r")
        .reset_index()
    )
    a.plot([-0.85, 0.85], [-0.85, 0.85], color=INK, lw=0.8, ls="--")
    dots(a, t.base, t.Plasma, TEAL, 16)
    z = t[t.gene == "MZB1"].iloc[0]
    dots(a, [z.base], [z.Plasma], RED, 24)
    a.annotate(
        "MZB1",
        (z.base, z.Plasma),
        xytext=(-0.67, 0.20),
        arrowprops=dict(arrowstyle="-", lw=0.65, shrinkA=1, shrinkB=3),
    )
    a.set(
        xlim=(-0.85, 0.85), ylim=(-0.85, 0.85), xlabel="Base partial r", ylabel="Adjusted partial r"
    )
    a.set_xticks([-0.5, 0, 0.5])
    a.set_yticks([-0.5, 0, 0.5])
    oral = "CELLxGENE 9fcb0b73-c734-40a5-be9c-ace7eea401c9"
    a = p.ax(
        "J",
        (0, 179, 41, 67),
        "MZB1",
        (15, 15, 3, 13),
        "gingiva_mapped rna_proxy",
        oral,
        "Percentage of donor RNA attributed to plasma cells (PC) and total MZB1 expression across 61,897 named gingival cells. Each point is one donor. The denominator is the sum of counts mapped to the atlas gene reference. HC indicates health (15 donors) and PD indicates periodontitis (10 donors). The rank correlation within study and diagnosis was 0.858. A two-sided test with 49,999 label permutations within strata gave BH q = 0.00038 over 57 genes.",
    )
    t = load("gingiva_mapped")
    t["share"] = t.total * t.lineage.eq("Plasma")
    v = t.groupby(["arm", "donor"])[["MZB1", "share", "total"]].sum().reset_index()
    for g, c in [("case", RED), ("control", BLUE)]:
        z = v[v.arm == g]
        dots(a, 100 * z.share / z.total, z.MZB1 * 1e6 / z.total, c, 21)
    a.text(0.05, 0.97, "ρ = 0.86", transform=a.transAxes, va="top")
    a.set_xlabel("PC RNA (%)")
    a.set_ylabel("MZB1 (CPM)")
    a.set_xticks([0, 45, 90])
    key(a, [("HC", BLUE), ("PD", RED)], x=0.43, y=1.02)
    a = p.ax(
        "K",
        (41, 179, 48, 67),
        "RNA split",
        (18, 15, 4, 13),
        "gingiva_parts gingiva_mapped oral_parts_test",
        oral,
        "PD minus health differences in mean donor CPM split into RNA share and within-lineage terms by symmetric decomposition. Rates are weighted by RNA contribution. MZB1 changed by +769.08 CPM, split into +792.55 from shifts in lineage shares and −23.47 from within-lineage abundance. The CLU contrast of −580 includes −275 from within-endothelial abundance. MZB1 composition and CLU within-cell changes each have q = 0.000356 across 114 aggregate contribution tests. Asterisks show BH q below 0.05. Donor condition was permuted within study 19,999 times.",
    )
    z = (
        load("gingiva_parts")
        .pivot(index="gene", columns="term", values="effect")
        .loc[["MZB1", "JCHAIN", "DERL3", "CD79A", "CXCL8", "IL1B", "SPARCL1", "CLU"]]
    )
    y = np.arange(len(z))[::-1]
    for i, (k, c) in enumerate([("Composition", GOLD), ("State", PURPLE)]):
        a.barh(y + 0.18 * (1 - 2 * i), z[k], height=0.32, color=c)
        ps = load("oral_parts_test").query("term==@k").set_index("gene")
        for yy, gene in zip(y, z.index):
            val = z.loc[gene, k]
            if ps.loc[gene, "q"] < 0.05:
                a.text(
                    val + np.sign(val) * 65,
                    yy + 0.18 * (1 - 2 * i) - 0.09,
                    "*",
                    ha="center",
                    va="center",
                )
    div0(a, "x")
    a.set_yticks(y, z.index)
    a.set_xlabel("Δ CPM")
    a.set_xticks([-400, 0, 800])
    a.set_xlim(-520, 990)
    key(a, [("Mix", GOLD), ("Within", PURPLE)], 0.39, 1.025, space=0.6)
    a = p.ax(
        "L",
        (89, 179, 49, 67),
        "Bulk MZB1",
        (21, 15, 4, 13),
        "gingiva_bulk gingiva_projected oral_sets",
        "GSE33774, GSE351251, GSE223328, GSE173078 and GSE223924",
        "Standardized MZB1 differences between PD and healthy groups in six contrasts across five studies. Only the base estimate in GSE223924 passes BH (q = 0.0031). Connected points add the atlas plasma expression proxy within each cohort. Rows show the numeric part of GEO accessions. Plus and minus denote EBV-positive and EBV-negative strata of GSE223328. GSE173078 includes age, sex and batch. No adjusted comparison passed BH correction.",
    )
    t = (
        load("gingiva_bulk")
        .query('gene=="MZB1"')
        .pivot(index="idx", columns="model", values="effect")
        .loc[["80", "125", "624", "625", "PD_RNA", "PD_RNA_2"]]
    )
    y = np.arange(6)[::-1]
    div0(a, "x")
    a.hlines(y, t.base, t.adjusted, color=INK, lw=0.85)
    for k, c in [("base", BLUE), ("adjusted", RED)]:
        dots(a, t[k], y, c, 20)
    a.set_yticks(y, ["33774", "351251", "223328+", "223328−", "173078", "223924"])
    a.set_xlim(-0.95, 1.75)
    a.set_ylim(-0.55, 5.55)
    a.set_xlabel("Δ SD")
    a.set_xticks([0, 1])
    key(a, [("Base", BLUE), ("Adj.", RED)], 0.25, 1.025, space=0.6)
    a.text(
        1.51, 0.34, "q = 0.003", ha="right", va="center", bbox=dict(fc="white", ec="none", pad=0.2)
    )
    a = p.ax(
        "M",
        (138, 179, 45, 67),
        "CLU",
        (11, 15, 2, 13),
        "vascular clu_endothelial vascular_delta",
        oral,
        "Each point represents a donor in the Williams source with ≥20 cells and ≥10,000 counts in the indicated endothelial subtype. A, C and V indicate GJA5+ arterial, CA4+ capillary and ACKR1+ venous cells. Segments show group means of log2(CPM + 1). Depth-adjusted estimates are −3.47, −1.57 and −1.60 in PD versus healthy samples. The paired arterial–capillary comparison is in S8.",
    )
    t = load("vascular").query("batch=='Williams'")
    for i, (gp, c) in enumerate([("control", BLUE), ("case", RED)]):
        for j, mk in enumerate(["GJA5", "CA4", "ACKR1"]):
            x = t[(t.arm == gp) & (t.marker == mk)].expr
            j = j + 0.18 * (2 * i - 1)
            dots(a, j + rng.uniform(-0.105, 0.105, len(x)), x, c, 13, alpha=0.85)
            a.plot([j - 0.14, j + 0.14], [x.mean()] * 2, color="black", lw=1, zorder=6)
    a.set_xticks([0, 1, 2], ["A", "C", "V"])
    a.set_ylabel("CLU log2 CPM")
    a.set_xlabel("Endothelium")
    a.set_ylim(1.3, 12.4)
    key(a, [("HC", BLUE), ("PD", RED)], 0.44, 1.025)
    note(p, "A", "H4 ≥ 0.8")
    note(p, "B", "q < 0.05")
    note(p, "C", "q = 0.0012")
    note(p, "D", "H4 ≥ 0.8")
    note(p, "F", "q < 0.05")
    note(p, "G", "q < 0.05")
    note(p, "I", "q < 0.05")
    note(p, "J", "q < 0.001")
    note(p, "K", "* q < 0.05")
    note(p, "M", "q < 0.007")
    p.save()


if __name__ == "__main__":
    main()
