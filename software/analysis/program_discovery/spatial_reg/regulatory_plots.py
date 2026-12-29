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
        (0, 0, 64, 65),
        "Genetic coverage",
        (20, 15, 5, 13),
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
        (64, 0, 55, 65),
        "Chromosome 5",
        (14, 15, 4, 13),
        "chr5_locus",
        CONF,
        h4
        + "The maximum posterior for each of two named genes at the same trait-specific lead variant, chr5:132435113:C:T in CD and chr5:132397705:G:C in IBD or UC. The UC GWAS did not meet the additional significance criterion. A third transcript without a resolved symbol is shown in S6.",
    )
    t = load("chr5_locus")
    for i, (g, c) in enumerate([("P4HA2", PURPLE), ("SLC22A5", TEAL)]):
        z = t[t.gene == g].groupby("trait").h4.max().reindex(["CD", "IBD", "UC"])
        a.plot(np.arange(3) + (0.11 if i else -0.11), z, "o", c=c, ms=5.6)
    a.set(xlim=(-0.48, 2.48), ylim=(0.90, 0.976), ylabel="Maximum H4")
    a.set_xticks([0, 1, 2], ["CD", "IBD", "UC"])
    a.set_yticks([0.90, 0.92, 0.94, 0.96])
    key(a, [("P4HA2", PURPLE), ("SLC22A5", TEAL)], 0.38, 1.015, space=0.45)
    a = p.ax(
        "C",
        (119, 0, 64, 65),
        "IBD cell contexts",
        (23, 10, 4, 12),
        "chr5_locus",
        CONF,
        "The highest H4 across available IBDverse contexts in each named cell class. White cells without numbers indicate no test. Classes follow the source annotations. "
        + h4,
    )
    t = t[t.gene.notna() & t.trait.eq("IBD") & t.cell_class.ne("unannotated")].pivot_table(
        index="cell_class", columns="gene", values="h4", aggfunc="max"
    )
    heat(a, t.values, t.columns, t.index, fmt=".2f", maxv=1.38)
    a = p.ax(
        "D",
        (0, 65, 64, 65),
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
        (64, 65, 55, 65),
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
        (119, 65, 64, 65),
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
        (0, 130, 64, 65),
        "Gingival methylation",
        (15, 11, 5, 13),
        "gingiva_methylation",
        METH,
        "Periodontitis versus health for 342,119 shared autosomal probes. A same-direction conjunction test used the larger P value and assigned 1 to opposite signs. Blue and red indicate 2,771 probes with BH q below 0.05. The axes retain different source scales.",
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
    a = p.ax(
        "H",
        (64, 130, 55, 65),
        "MZB1 in gingiva",
        (12, 15, 4, 13),
        "paired_residuals oral_paired_rna oral_paired_cpg",
        "GSE173081 and GSE173078",
        "Matched methylation at cg18297349 and MZB1 RNA abundance in 36 specimens after regression on diagnostic group, sex, age and batch. Each group has 12 specimens. The line is a least-squares fit. The partial Pearson r was −0.692. HC indicates health, GI gingivitis and PD periodontitis.",
    )
    t = load("paired_residuals").query("gene=='MZB1' and model=='base'")
    for k, c in [("control", BLUE), ("gingivitis", GOLD), ("case", RED)]:
        z = t[t.arm == k]
        dots(a, z.cpg, z.rna, c, 18)
    x = np.array([t.cpg.min(), t.cpg.max()])
    a.plot(x, np.polyval(np.polyfit(t.cpg, t.rna, 1), x), lw=1.05, c=INK)
    a.set_xlabel("cg18297349 residual")
    a.set_ylabel("RNA residual")
    a.set_xticks([-0.5, 0, 0.5])
    a.set_ylim(-4.25, 5.4)
    key(a, [("HC", BLUE), ("GI", GOLD), ("PD", RED)], 0.43, 1.015, ncol=3)
    a = p.ax(
        "I",
        (119, 130, 64, 65),
        "Plasma cell proxy",
        (16, 11, 5, 13),
        "paired_partial gingiva_matched",
        "GSE173081, GSE173078 and GSE267170",
        "Partial correlations in 28 selected probe–gene pairs before and after adjustment for the mean standardized expression of CD38, SDC1, PRDM1 and XBP1. The adjusted MZB1 association was −0.447. These genes form an expression proxy, not a measured cell fraction.",
    )
    t = (
        load("paired_partial")
        .pivot(index=["probe", "gene"], columns="model", values="partial_r")
        .reset_index()
    )
    a.plot([-0.85, 0.85], [-0.85, 0.85], color=INK, lw=0.8, ls="--")
    dots(a, t.base, t.proxy, TEAL, 18)
    z = t[t.gene == "MZB1"].iloc[0]
    dots(a, [z.base], [z.proxy], RED, 25)
    a.annotate(
        "MZB1",
        (z.base, z.proxy),
        xytext=(-0.7, 0.15),
        arrowprops=dict(arrowstyle="-", lw=0.65, shrinkA=1, shrinkB=3),
    )
    a.set(
        xlim=(-0.85, 0.85), ylim=(-0.85, 0.85), xlabel="Base partial r", ylabel="Adjusted partial r"
    )
    a.set_xticks([-0.5, 0, 0.5])
    a.set_yticks([-0.5, 0, 0.5])
    order = ["T_IFN", "M_IFN", "M_IL6", "T_cycle", "E_DUOX", "G_CCL3", "A_SOCS"]
    labels = ["T IFN", "M IFN", "M IL6", "T cycle", "E DUOX", "G CCL3", "A SOCS"]
    a = p.ax(
        "J",
        (0, 196, 92, 50),
        "Spatial program shifts",
        (19, 9, 4, 8),
        "program_spatial program_pairs program_coverage atlas_sets",
        "GSE206391, GSE202011 and CELLxGENE 00ba8341-48ec-4e4e-bb56-be0dd2dd7913",
        "Mean paired differences in tissue-level program scores for psoriasis in two cohorts, atopic dermatitis, psoriatic arthritis and Sjögren disease. Skin comparisons use lesions versus nonlesions. Glands compare high with low immune scores. Each score averages log2(CPM + 1) across available members. Missing tiles did not meet coverage criteria. T, M, E, G and A denote T cells, monocytes and macrophages, epithelial cells, microglia and astrocytes at discovery. Spatial signals have no fixed cellular origin.",
    )
    ts = (
        load("program_spatial")
        .pivot(index="program", columns="cohort", values="mean")
        .loc[order, ["PsO-1", "PsO-2", "AD", "PsA", "SS"]]
    )
    heat(a, ts.values, ts.columns, labels, fmt=".2f", minv=-2.45, maxv=2.45, cm=DIV)
    a = p.ax(
        "K",
        (92, 196, 91, 50),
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
    p.save()


def supp():
    p = Sheet("S6", height=236)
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
        (0, 0, 61, 60),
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
    t = load("genes80")
    allele = t.gwas_lead.str.split(":").str[-2:]
    t["palindrome"] = allele.apply(lambda p: set(p) in [set("AT"), set("GC")])
    t["same"] = t.gwas_lead == t.qtl_lead
    t["nonpal"] = t.same & (~t.palindrome)
    t["snp"] = allele.apply(lambda p: len(p[0]) == len(p[1]) == 1)
    t["usable"] = t.nonpal & t.snp
    r = (
        t.groupby("trait")
        .agg(
            n=("gwas_lead", "size"),
            same=("same", "sum"),
            palindrome=("palindrome", "sum"),
            usable=("usable", "sum"),
        )
        .reset_index()
    )
    save(r, "lead_agreement")
    a = p.ax(
        "B",
        (61, 0, 61, 60),
        "Lead variants",
        (14, 15, 4, 13),
        "lead_agreement genes80",
        CONF,
        "Of all tests at H4 ≥ 0.80, fractions with identical GWAS and eQTL lead identifiers and the subset with a shared nonpalindromic SNP. Alternate lead variants can tag the same signal. No effect directions are inferred.",
    )
    x = np.arange(len(r))
    for i, (f, c) in enumerate([("same", BLUE), ("usable", TEAL)]):
        a.bar(x + 0.18 * (2 * i - 1), r[f] / r.n * 100, width=0.32, color=c)
    a.set_ylabel("Matched leads (%)")
    a.set_xticks(x, r.trait)
    a.set_ylim(0, 9)
    key(a, [("All", BLUE), ("Unambiguous", TEAL)], 0.46, 1.025, space=0.6)
    a = p.ax(
        "C",
        (122, 0, 61, 60),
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
        (0, 60, 61, 59),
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
        (61, 60, 61, 59),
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
        (122, 60, 61, 59),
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
        (0, 119, 61, 59),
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
            (61 * (i + 1), 119, 61, 59),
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
        (0, 178, 89, 58),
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
    a.set_xlabel("Replicating probes (%)")
    a.set_xticks([-0.4, 0, 0.4, 0.8], ["0.4", "0", "0.4", "0.8"])
    div0(a, "x")
    key(a, [("Lower", BLUE), ("Higher", RED)], 0.42, 1.015)
    a = p.ax(
        "K",
        (89, 178, 94, 58),
        "CpG and RNA associations",
        (24, 14, 5, 13),
        "paired_partial",
        "GSE173081 and GSE173078",
        "The six genes with the strongest absolute baseline correlations among 28 jointly selected probes. Only the highest absolute correlation per gene is shown. Points and Fisher 95% intervals are shown before and after adjustment for the four-gene plasma cell proxy. Intervals are descriptive after selection.",
    )
    t = load("paired_partial")
    order = (
        t[t.model == "base"]
        .assign(m=lambda w: w.partial_r.abs())
        .sort_values("m", ascending=False)
        .drop_duplicates("gene")
        .head(6)
        .probe
    )
    for i, (f, c) in enumerate([("base", BLUE), ("proxy", RED)]):
        z = t[t.model == f].set_index("probe").loc[order]
        forest(a, np.arange(6)[::-1] + 0.165 * (1 - 2 * i), z, c, var="partial_r", ms=15)
    a.set_yticks(np.arange(6)[::-1], z.gene)
    a.set_xlim(-1, 1)
    a.set_xlabel("Partial r")
    div0(a, "x")
    key(a, [("Base", BLUE), ("+ proxy", RED)], 0.44, 1.015)
    p.save()


if __name__ == "__main__":
    if "S6" not in sys.argv:
        main()
    if "F5" not in sys.argv:
        supp()
