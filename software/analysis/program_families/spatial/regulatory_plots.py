from panels import *

CONF = "bulk comparison genetic tables (IBDverse colocalizations)"
METH = "GSE173081 and GSE267170"
ATAC = "GSE277496 and GSE280714"
CHIP = "GSE294235"
h4 = "H4 is the posterior probability of a shared association signal under the source model. "
cn = "Each unit contributes only reference atlas high-confidence named cells passing joint QC. Barcodes were checked against the original joint count matrix. "


def main():
    p = Sheet("F5", height=246)
    a = p.ax(
        "A",
        (0, 0, 55, 58),
        "Genetic coverage",
        (18, 15, 5, 13),
        "genetic_coverage",
        CONF,
        "Among 115 expression candidates, bars show the number of genes tested and meeting each criterion. These are source q below 0.05 for basal and interaction eQTL or cis pQTL, H4 at least 0.8 for colocalization and a rescan P below 5 × 10⁻⁸ for GWAS windows. The GWAS and QTL collections differ in trait coverage.",
    )
    t = load("genetic_coverage").query("scope=='union115'").iloc[0]
    ts = t[["base_test", "interaction_test", "protein_test", "coloc_test", "rescan_gene"]].to_numpy(
        float
    )
    y = np.arange(len(ts))[::-1]
    hit = t[["base_q05", "interaction_q05", "pgen_q05", "pp80", "rescan_hit"]].to_numpy(float)
    a.barh(y, ts, color=PAL[15], height=0.59)
    a.barh(y, hit, color=BLUE, height=0.59)
    for v, j in zip(hit.astype(int), y):
        a.text(max(5, min(116, ts[len(hit) - 1 - j])) + 3, j, str(v), ha="left", va="center")
    a.set_yticks(y, ["eQTL", "Int. QTL", "cis pQTL", "Coloc", "GWAS"])
    a.set_xlim(0, 137)
    a.set_xticks([0, 50, 100])
    a.set_xlabel("Genes")
    key(a, [("Tested", PAL[15]), ("Passed", BLUE)], x=0.4, y=1.015)
    a = p.ax(
        "B",
        (55, 0, 60, 58),
        "Genes per GWAS lead",
        (13, 14, 4, 9),
        "genetic_resolution genetic_counts genes80",
        CONF,
        "Among 161 CD, 164 IBD and 117 UC lead IDs with H4 ≥ 0.8 in the main model, the bars show the fraction implicating ≥2 Ensembl IDs across all contexts, within at least one broad cell class, or within at least one exact source context. The same denominator applies within each phenotype. Lead IDs do not represent independent loci.",
    )
    t = (
        load("genetic_counts")
        .query("h==0.8 and strict==0")
        .set_index("trait")
        .loc[["CD", "IBD", "UC"]]
    )
    cols = ["genes", "same_class", "same_context"]
    cs = [BLUE, TEAL, GOLD]
    for j, (k, c) in enumerate(zip(cols, cs)):
        a.bar(np.arange(3) + 0.26 * (j - 1), 100 * t[k] / t.n, width=0.235, color=c)
    a.set_ylabel("Multigene leads (%)")
    a.set_xticks(np.arange(3), t.index)
    a.set_ylim(0, 52)
    key(a, list(zip(["Any", "Class", "Exact"], cs)), 0.44, 1.02, ncol=3, space=0.55)
    a = p.ax(
        "C",
        (115, 0, 68, 58),
        "IBD at chr5:132397705",
        (22, 9, 3, 9),
        "chr5_locus genetic_resolution",
        CONF,
        "Maximum H4 per annotated cell class for three gene IDs linked to the same combined IBD GWAS lead. ID denotes ENSG00000283782. Blank cells indicate no test. All 13 contexts with H4 ≥ 0.8 supported one gene each, including distinct epithelial contexts for P4HA2 and SLC22A5. "
        + h4,
    )
    t = (
        load("chr5_locus")
        .query("trait=='IBD' and cell_class!='unannotated'")
        .pivot_table(index="cell_class", columns="ensembl", values="h4", aggfunc="max")
    )
    heat(a, t.values, ["P4HA2", "SLC22A5", "ID"], t.index, fmt=".2f", maxv=1.33)
    a = p.ax(
        "D",
        (0, 58, 60, 57),
        "Joint RNA and ATAC",
        (15, 15, 4, 13),
        "atac_correlation",
        ATAC,
        cn
        + "Each point is a library-specific Spearman correlation across genes between RNA counts and summed ATAC counts. Peak midpoints were linked to their nearest TSS within 2 kb. Five monocyte and macrophage libraries include three CD cases and two controls. The T-cell dataset has only three eligible CD libraries.",
    )
    t = load("atac_correlation").query("window==2000")
    for i, (l, arm, c) in enumerate(
        [("MonoMac", "control", BLUE), ("MonoMac", "case", RED), ("T", "case", RED)]
    ):
        z = t[(t.lineage == l) & (t.arm == arm)].rho
        dots(a, np.linspace(-0.14, 0.14, len(z)) + i, z, c, 24)
        a.plot([i - 0.25, i + 0.25], [z.median()] * 2, color="black", lw=1.1)
    a.set_xticks([0, 1, 2], ["MNP", "MNP", "T"])
    a.set_ylabel("Spearman ρ")
    a.set_xlim(-0.5, 2.5)
    a.set_ylim(0.30, 0.65)
    key(a, [("Control", BLUE), ("CD", RED)], 0.48, 1.015)
    a = p.ax(
        "E",
        (60, 58, 57, 57),
        "MNP differences",
        (13, 10, 4, 13),
        "atac_delta",
        "GSE277496",
        "Mean CD minus control differences in log2 CPM plus one for 9,029 genes with an accessible peak within 2 kb in all five libraries. Color intensity indicates local density. The across-gene Spearman correlation was computed without a gene-independence test.",
    )
    t = load("atac_delta")
    density(a, t.RNA_log, t.ATAC_log, 48)
    div0(a)
    a.set(xlabel="Δ RNA", ylabel="Δ ATAC", ylim=(-2, 4.8), xlim=(-3, 7))
    a.set_xticks([-2, 0, 2, 4, 6])
    a.text(0.48, 0.97, "ρ = −0.002", transform=a.transAxes, va="top")
    a = p.ax(
        "F",
        (117, 58, 66, 57),
        "Promoter overlap",
        (16, 15, 5, 13),
        "peak_overlap",
        CHIP + " and GSE277496",
        "Observed versus expected number of TSS-linked genes shared by ATAC in all five CD study libraries and each histone mark in the separate RA study. The comparison uses 2,000 randomizations preserving mark coverage within 5 Mb blocks. This analysis addresses promoter overlap across studies, independent of disease status.",
    )
    t = load("peak_overlap")
    for g, c in [("H3K4me3", RED), ("H3K27me3", PURPLE)]:
        z = t.query("mark==@g").sort_values("window")
        a.plot(np.arange(4), z.obs / z.expected, color=c, marker="o", ms=4)
    a.set_xticks(range(4), ["0.5", "1", "2", "5"])
    a.set_xlabel("TSS distance (kb)")
    a.set_ylabel("Observed / expected")
    a.set_ylim(0.25, 1.65)
    a.axhline(1, c=INK, lw=0.75, ls="--")
    key(a, [("H3K4me3", RED), ("H3K27me3", PURPLE)], 0.40, 1.015, space=0.4)
    a = p.ax(
        "G",
        (0, 115, 56, 64),
        "Gingival methylation",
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
        ax.set(xlim=(-0.74, 0.69), ylim=(-4.4, 5.3))
        ax.set_xticks([-0.5, 0, 0.5], ["−.5", "0", ".5"])
        ax.set_yticks([-4, -2, 0, 2, 4])
        ax.text(0.5, 1.015, lab, transform=ax.transAxes, ha="center", va="bottom")
        if not i:
            ax.set_ylabel("RNA residual")
        ax.text(
            0.5,
            0.03 if i else 0.85,
            "r = −.16" if i else "r = −.69",
            ha="center",
            va="bottom",
            transform=ax.transAxes,
        )
    key(a, [("HC", BLUE), ("GI", GOLD), ("PD", RED)], x=1.3, y=1.15, ncol=3)
    a.set_xlabel("Methylation residual")
    a.xaxis.set_label_coords(1.34, -0.18)
    a = p.ax(
        "I",
        (132, 115, 51, 64),
        "28 CpG associations",
        (13, 11, 4, 13),
        "partial_retest matched_recheck",
        "GSE173081, GSE173078 and GSE267170",
        "Partial correlations for 28 selected CpG–gene pairs, before and after including the plasma expression proxy. The diagonal indicates no change. Proxy adjustment is a sensitivity analysis of tissue composition and shared cell state.",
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
        "gingiva_mapped",
        oral,
        "Percentage of donor RNA attributed to plasma cells (PC) and total MZB1 expression across 61,897 named gingival cells. Each point is one donor. The denominator is the sum of counts mapped to the atlas gene reference. HC indicates health (15 donors) and PD indicates periodontitis (10 donors).",
    )
    t = load("gingiva_mapped")
    t["share"] = t.total * t.lineage.eq("Plasma")
    v = t.groupby(["arm", "donor"])[["MZB1", "share", "total"]].sum().reset_index()
    for g, c in [("case", RED), ("control", BLUE)]:
        z = v[v.arm == g]
        dots(a, 100 * z.share / z.total, z.MZB1 * 1e6 / z.total, c, 21)
    a.set_xlabel("PC RNA (%)")
    a.set_ylabel("MZB1 (CPM)")
    a.set_xticks([0, 45, 90])
    key(a, [("HC", BLUE), ("PD", RED)], x=0.43, y=1.02)
    a = p.ax(
        "K",
        (41, 179, 48, 67),
        "RNA change",
        (18, 15, 4, 13),
        "gingiva_parts gingiva_mapped",
        oral,
        "PD minus health differences in mean donor CPM split into RNA share and within-lineage terms by symmetric decomposition. Rates are weighted by RNA contribution. MZB1 changed by +769.08 CPM, split into +792.55 from shifts in lineage shares and −23.47 from within-lineage abundance. The CLU contrast of −580 includes −275 from within-endothelial abundance.",
    )
    z = (
        load("gingiva_parts")
        .pivot(index="gene", columns="term", values="effect")
        .loc[["MZB1", "JCHAIN", "DERL3", "CD79A", "CXCL8", "IL1B", "SPARCL1", "CLU"]]
    )
    y = np.arange(len(z))[::-1]
    for i, (k, c) in enumerate([("Composition", GOLD), ("State", PURPLE)]):
        a.barh(y + 0.18 * (1 - 2 * i), z[k], height=0.32, color=c)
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
        "Standardized MZB1 differences between PD and healthy groups in six contrasts across five studies. Connected points add the atlas plasma expression proxy within each cohort. Rows show the numeric part of GEO accessions. Plus and minus denote EBV-positive and EBV-negative strata of GSE223328. GSE173078 includes age, sex and batch. No adjusted comparison passed BH correction.",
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
    a = p.ax(
        "M",
        (138, 179, 45, 67),
        "Vascular CLU",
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
    p.save()


def supp():
    rng.bit_generator.state = np.random.default_rng(3481).bit_generator.state
    p = Sheet("S6", height=247)
    z = read(Gr / "panel_gwas.tsv")
    u = read(Gr / "rescan_qc.tsv")
    ch = (z.chr.astype(str) == "6") & z.position.between(25000000, 34000000)
    drugs = {1.01: "RA", 1.02: "SLE", 2.01: "CD", 2.02: "UC", 6.01: "PsO", 8.01: "PD"}
    t = u.groupby("disease_id").agg(
        studies=("project", "size"), windows=("target_windows", "sum"), hits=("target_hits", "sum")
    )
    t["outside"] = z[~ch].groupby("disease_id").size().reindex(t.index, fill_value=0)
    t["disease"] = t.index.map(drugs)
    assert t.hits.sum() == 520 and t.outside.sum() == 77
    save(t.reset_index(), "gwas_windows")
    a = p.ax(
        "A",
        (0, 0, 61, 49),
        "GWAS windows",
        (13, 15, 4, 13),
        "gwas_windows",
        "GWAS Catalog, 172 source datasets",
        "Windows with P below 5 × 10⁻⁸ per 1,000 valid scans of 115 candidate genes. The second bar removes hits led by the extended MHC at chr6 25–34 Mb while retaining the full denominator. PD indicates periodontitis.",
    )
    y = np.arange(6)[::-1]
    for i, (f, c) in enumerate([("hits", BLUE), ("outside", PAL[3])]):
        a.barh(y + 0.17 * (1 - 2 * i), 1000 * t[f] / t.windows, color=c, height=0.31)
    a.set_yticks(y, t.disease)
    a.set_xlabel("Hits per 1,000 windows")
    a.set_xlim(0, 40)
    key(a, [("All", BLUE), ("Outside MHC", PAL[3])], 0.43, 1.025, space=0.6)
    a = p.ax(
        "B",
        (61, 0, 61, 49),
        "IBD signal resolution",
        (14, 14, 4, 12),
        "genetic_counts genetic_resolution",
        CONF,
        "Proportion of IBD lead IDs with two or more Ensembl IDs within any single exact context. The strict group also requires the original GWAS and eQTL thresholds and agreement with the source eQTL lead. The reference set decreases as the threshold rises.",
    )
    for f, c in [(0, BLUE), (1, TEAL)]:
        z = load("genetic_counts").query('trait=="IBD" and strict==@f').sort_values("h")
        a.plot(z.h, z.same_context / z.n * 100, "o-", c=c)
    a.set_ylabel("Multigene leads (%)")
    a.set_xlabel("Minimum H4")
    a.set_xticks([0.80, 0.90, 0.99])
    a.set_ylim(-1.5, 27)
    key(a, [("All", BLUE), ("Strict", TEAL)], 0.46, 1.01, space=0.6)
    a = p.ax(
        "C",
        (122, 0, 61, 49),
        "Competing signals",
        (13, 15, 4, 13),
        "chr5_locus",
        CONF,
        "All main-model contexts across CD, IBD and UC for the three transcripts at the highlighted chromosome 5 locus. ID denotes ENSG00000283782. H3 supports two distinct association signals, H4 a shared signal.",
    )
    t = load("chr5_locus")
    a.plot([0, 1], [1, 0], lw=0.7, color=INK)
    for g, c in [("P4HA2", PURPLE), ("SLC22A5", TEAL), ("ID", PAL[3])]:
        z = t[t.gene.fillna("ID") == g]
        dots(a, z.h3, z.h4, c, 13, alpha=0.72)
    a.set(xlabel="H3", ylabel="H4", xlim=(-0.05, 1.03), ylim=(-0.04, 1.05))
    a.set_xticks([0, 0.5, 1])
    a.set_yticks([0, 0.5, 1])
    key(a, [("P4HA2", PURPLE), ("SLC22A5", TEAL), ("ID", PAL[3])], 0.44, 1.025, space=0.42, ncol=3)
    a = p.ax(
        "D",
        (0, 49, 61, 49),
        "Posterior threshold",
        (16, 15, 4, 13),
        "thresholds",
        CONF,
        "Numbers of distinct Ensembl gene identifiers meeting each H4 cutoff in the main model. CD and UC overlap with the combined IBD phenotype and are plotted separately.",
    )
    t = load("thresholds").query('model=="main"')
    for tr, c in [("CD", RED), ("UC", PURPLE), ("IBD", BLUE)]:
        w = t[t.trait == tr]
        a.plot(w.threshold, w.gene_ids, color=c, marker="o", ms=3.6)
    key(a, [("CD", RED), ("UC", PURPLE), ("IBD", BLUE)], 0.42, 1.025, ncol=3)
    a.set_xlabel("Minimum H4")
    a.set_ylabel("Gene IDs")
    a.set_xticks([0.5, 0.65, 0.8, 0.95])
    a.set_xlim(0.48, 1.02)
    a = p.ax(
        "E",
        (61, 49, 61, 49),
        "Matched background",
        (14, 15, 4, 13),
        "genetic_matched genetic_background",
        CONF,
        "A null distribution from 5,000 draws of 94 testable candidate genes matched by numbers of colocalization, basal and interaction eQTL tests. One gene met H4 ≥ 0.8. The strict subset also required GWAS P below 5 × 10⁻⁸, adjusted eQTL P below 0.05 and agreement with the source QTL lead. The vertical line marks the observed count for both criteria.",
    )
    t = load("genetic_matched")
    for f, c in [("pp80", BLUE), ("strict_support", RED)]:
        w = t[t.criterion == f].null.value_counts(normalize=True).sort_index()
        a.plot(w.index, w * 100, c=c, marker="o", ms=3)
        a.fill_between(w.index, w * 100, color=c, alpha=0.12, lw=0)
    a.axvline(1, c=INK, ls="--", lw=0.9)
    key(a, [("H4 ≥ 0.8", BLUE), ("Strict", RED)], 0.45, 1.025)
    a.set(xlim=(-0.4, 11.5), xlabel="Genes meeting cutoff", ylabel="Random draws (%)")
    a.set_xticks([0, 3, 6, 9])
    a = p.ax(
        "F",
        (122, 49, 61, 49),
        "ATAC windows",
        (14, 15, 4, 13),
        "atac_correlation",
        ATAC,
        "Each trajectory shows Spearman correlation of TSS-linked accessibility and RNA across genes from one joint library, allowing peak midpoints within four distances of the TSS. The T-cell series includes CD cases only.",
    )
    t = load("atac_correlation")
    for _, z in t.groupby("sample"):
        c = TEAL if z.lineage.iloc[0] == "T" else RED if z.arm.iloc[0] == "case" else BLUE
        a.plot(np.arange(4), z.sort_values("window").rho, color=c, marker="o", ms=3)
    a.set_xlabel("TSS distance (kb)")
    a.set_ylabel("Spearman ρ")
    a.set_xticks([0, 1, 2, 3], ["0.5", "1", "2", "5"])
    key(a, [("HC", BLUE), ("CD", RED), ("CD T", TEAL)], 0.45, 1.025, ncol=3, space=0.65)
    a = p.ax(
        "G",
        (0, 98, 61, 49),
        "Repeated intervals",
        (15, 15, 4, 12),
        "chip_qc",
        CHIP,
        "Numbers of submitted ChIP rows and distinct intervals by histone mark. All repeated intervals had identical sample vectors. Only distinct peaks were used.",
    )
    t = load("chip_qc").sort_values("mark", ascending=False)
    x = np.arange(2)
    for i, (f, c) in enumerate([("raw", PAL[15]), ("unique_interval", BLUE)]):
        a.bar(x + 0.18 * (2 * i - 1), t[f] / 1000, width=0.32, color=c)
    a.set_xticks(x, ["H3K4me3", "H3K27me3"])
    a.set_ylabel("Peaks (thousands)")
    a.set_xlim(-0.52, 1.55)
    key(a, [("Rows", PAL[15]), ("Unique", BLUE)], 0.42, 1.025)
    t = load("chip_tests")
    for i, mark in enumerate(["H3K4me3", "H3K27me3"]):
        a = p.ax(
            "HI"[i],
            (61 * (i + 1), 98, 61, 49),
            mark + " in RA",
            (14, 10, 4, 13),
            "chip_tests",
            CHIP,
            "Mean intensity versus RA minus healthy difference per distinct interval in the shared K1 batch. The signed source values were transformed by asinh divided by log 2. Welch tests were adjusted by BH within mark. No peak passed FDR 0.05.",
        )
        z = t[t.mark == mark]
        density(a, z["mean"], z.effect, 55)
        div0(a, "y")
        a.set(xlabel="Mean intensity", ylabel="RA − healthy", xlim=(2, 15), ylim=(-3.35, 2.8))
        a.set_xticks([3, 6, 9, 12, 15])
    a = p.ax(
        "J",
        (0, 147, 85, 50),
        "CpG context",
        (24, 14, 6, 13),
        "methyl_island",
        METH,
        "Fraction of all matched probes in each CpG island context passing the joint directional test and BH q below 0.05. The denominator is specific to the context. Probes without an island annotation are omitted.",
    )
    t = load("methyl_island")
    t = t[t.island != "No annotation"]
    y = np.arange(len(t))[::-1]
    a.barh(y, 100 * t.up / t.tested, color=RED, height=0.5)
    a.barh(y, -100 * t.down / t.tested, color=BLUE, height=0.5)
    a.set_yticks(
        y,
        t.island.str.replace("_", " ").str.replace("Shelf", "shelf").str.replace("Shore", "shore"),
    )
    a.set_xlabel("Joint hits (%)")
    a.set_xticks([-0.4, 0, 0.4, 0.8], ["0.4", "0", "0.4", "0.8"])
    div0(a, "x")
    key(a, [("Lower", BLUE), ("Higher", RED)], 0.42, 1.015)
    order = ["T_IFN", "M_IFN", "M_IL6", "T_cycle", "E_DUOX", "G_CCL3", "A_SOCS"]
    labels = ["T IFN", "M IFN", "M IL6", "T cycle", "E DUOX", "G CCL3", "A SOCS"]
    a = p.ax(
        "K",
        (85, 147, 98, 50),
        "Regulatory evidence by program",
        (19, 9, 4, 8),
        "program_genetics program_evidence atlas_sets",
        "IBDverse, GSE277496 and GSE280714",
        "Counts among 30 members per program. ATAC requires TSS coverage in all libraries within the indicated lineage. The eQTL column counts genes passing source q below 0.05. Tested and H4 count genes with an IBD colocalization test and with H4 at least 0.8, respectively. E DUOX was trained in IBDverse. Its same-source evidence is omitted here and retained separately in the data. No test of the six other programs passed BH correction with a QTL coverage-matched background.",
    )
    z = (
        load("program_genetics")
        .set_index("program")
        .loc[order, ["MNP", "T", "eQTL", "tested", "hit"]]
        .astype(float)
    )
    z.loc["E_DUOX", ["eQTL", "tested", "hit"]] = np.nan
    heat(a, z.values, ["MNP", "T", "eQTL", "Tested", "H4"], labels, maxv=42)
    a = p.ax(
        "L",
        (0, 197, 99, 50),
        "CpG–RNA correlations",
        (29, 9, 5, 8),
        "partial_retest matched_recheck oral_sets",
        "GSE173081 and GSE173078",
        "Partial Pearson correlations for the six genes with largest absolute base r. Only the strongest probe per gene is shown. Successive models add plasma, four immune or all estimable lineage signatures. All adjust for diagnostic group, sex, age and batch. These are descriptive post-selection estimates.",
    )
    t = load("partial_retest")
    v = (
        t[t.model == "base"]
        .assign(m=t.r.abs())
        .sort_values("m", ascending=False)
        .drop_duplicates("gene")
        .head(6)
    )
    z = t.pivot(index="probe", columns="model", values="r").loc[
        v.probe, ["base", "Plasma", "immune", "all"]
    ]
    heat(
        a,
        z.values,
        ["Base", "Plasma", "Immune", "All"],
        v.gene,
        fmt=".2f",
        minv=-1.15,
        maxv=1.15,
        cm=DIV,
    )
    a = p.ax(
        "M",
        (99, 197, 84, 50),
        "MZB1 sensitivity",
        (24, 10, 5, 12),
        "sensitivity_mz partial_retest projected_36",
        "GSE173081 and GSE173078",
        "Partial correlations for cg18297349 and MZB1. Points omit each of 13 measured markers or each of 36 specimens. The two split sets contain alternating markers in descending order of atlas specificity. The vertical line is the adjusted full-data estimate.",
    )
    t = load("sensitivity_mz")
    for i, (k, c) in enumerate([("Omit marker", TEAL), ("Omit sample", BLUE), ("Split", GOLD)]):
        v = t.loc[t.kind == k, "r"]
        dots(a, v, 2 - i + rng.uniform(-0.19, 0.19, len(v)), c, 15, alpha=0.85)
    a.set_yticks([2, 1, 0], ["Drop gene", "Drop sample", "Split set"])
    a.set_ylim(-0.5, 2.5)
    a.set_xlabel("Partial r")
    a.set_xlim(-0.45, 0.1)
    a.axvline(
        load("partial_retest").query("gene=='MZB1' and model=='Plasma'").r.iloc[0],
        ls="--",
        c=INK,
        lw=0.7,
    )
    div0(a, "x")
    p.save()


if __name__ == "__main__":
    if "S6" not in sys.argv:
        main()
    if "F5" not in sys.argv:
        supp()
