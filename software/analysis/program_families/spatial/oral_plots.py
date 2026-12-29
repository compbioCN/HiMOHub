from panels import *

oral = "CELLxGENE 9fcb0b73-c734-40a5-be9c-ace7eea401c9"
qc = "At least 20 named cells and 10,000 counts per donor and lineage were required for RNA. Black bars indicate group means."


def oral_panels():
    p = Sheet("S8", height=242)
    a = p.ax(
        "A",
        (0, 0, 41, 59),
        "Plasma cells",
        (13, 10, 4, 9),
        "gingiva_mapped",
        oral,
        "Fraction of plasma cells in 61,897 named gingival cells by donor with zeros retained. Healthy controls (HC, 15 donors) and periodontitis (PD, ten donors) are compared. Black bars show the means.",
    )
    t = load("gingiva_mapped")
    t["pc"] = t.n * t.lineage.eq("Plasma")
    v = t.groupby(["donor", "arm"])[["pc", "n"]].sum().reset_index()
    strip(
        a,
        [100 * w.pc / w.n for w in (v[v.arm == k] for k in ["control", "case"])],
        [BLUE, RED],
        ["HC", "PD"],
        "Plasma cells (%)",
    )
    a = p.ax(
        "B",
        (41, 0, 46, 59),
        "Plasma MZB1",
        (13, 14, 5, 12),
        "gingiva_mapped depth_effects",
        oral,
        "MZB1 in plasma cells as log2(CPM + 1) versus mean mapped library size. Each point is one of 11 HC and ten PD donors with ≥20 plasma cells and ≥10,000 mapped counts.",
    )
    v = t.query("lineage=='Plasma' and n>=20 and total>=10000")
    for k, c in [("control", BLUE), ("case", RED)]:
        w = v[v.arm == k]
        dots(a, np.log2(w.total / w.n), np.log2(1 + 1e6 * w.MZB1 / w.total), c, 16)
    key(a, [("HC", BLUE), ("PD", RED)], x=0.4, y=1.02)
    a.set_xticks([10, 12, 14])
    a.set_xlabel("log2 depth")
    a.set_ylabel("MZB1 log2 CPM")
    a = p.ax(
        "C",
        (87, 0, 52, 59),
        "Depth control",
        (14, 14, 5, 12),
        "depth_effects gingiva_mapped",
        oral,
        "Donor-level PD versus HC differences in plasma cell MZB1 (10 vs 11) and endothelial CLU (9 vs 14). Raw contrasts and contrasts adjusted for log2 mean depth and source batch have 95% HC3 intervals. Differences in log2(CPM + 1) weight eligible donors equally within each lineage.",
    )
    t = load("depth_effects")
    for j, (k, c) in enumerate([("Raw", BLUE), ("Both", RED)]):
        z = t.query("model==@k").set_index("gene").loc[["MZB1", "CLU"]]
        xs = np.arange(2) + 0.13 * (j * 2 - 1)
        a.vlines(xs, z.lo, z.hi, color=c, lw=1.3)
        dots(a, xs, z.effect, c, 18)
    a.set_xticks([0, 1], ["MZB1", "CLU"])
    a.set_xlim(-0.5, 1.5)
    a.set_ylabel("PD − HC (log2 CPM)")
    div0(a, "y")
    key(a, [("Raw", BLUE), ("Adjusted", RED)], x=0.4, y=1.02, space=0.6)
    a = p.ax(
        "D",
        (139, 0, 44, 59),
        "CLU log2 CPM",
        (14, 10, 4, 12),
        "vascular vascular_delta clu_endothelial",
        oral,
        "CLU contrast between GJA5+ arterial and CA4+ capillary endothelial cells in seven PD and 13 HC donors from the Williams subset, requiring ≥20 cells and ≥10,000 counts for both subtypes. Black segments show the group means of donor contrasts. After accounting for differences in log2 depth, the PD effect was −1.97 log2 units (95% CI −3.04 to −0.89, BH q = 0.0037 across three subtype comparisons).",
    )
    v = (
        load("vascular")
        .query("batch=='Williams'")
        .pivot(index=["donor", "arm"], columns="marker", values="expr")
        .dropna(subset=["GJA5", "CA4"])
        .reset_index()
    )
    strip(
        a,
        [w.GJA5 - w.CA4 for w in (v[v.arm == k] for k in ["control", "case"])],
        [BLUE, RED],
        ["HC", "PD"],
        "Artery − capillary",
    )
    div0(a, "y")
    a = p.ax(
        "E",
        (0, 60, 61, 62),
        "Salivary CLU",
        (22, 15, 4, 13),
        "saliva_clu",
        "PRIDE PXD007535",
        "Salivary SRM mean differences and 95% intervals in aggressive or chronic periodontitis (18 and 15 participants) relative to health or gingivitis (18 each). Both subtypes share reference participants. Effects use the original scale. Neither gingivitis contrast passed BH correction.",
    )
    t = load("saliva_clu")
    for i, (g, c) in enumerate([("Healthy", BLUE), ("Gingivitis", GOLD)]):
        z = t[t.reference == g].set_index("case").loc[["Aggressive", "Chronic"]]
        forest(a, np.arange(2)[::-1] + 0.13 * (1 - 2 * i), z, c)
    a.set_yticks([1, 0], z.index)
    a.set_xlim(-4.1, 1.23)
    a.set_xticks([-4, -2, 0, 1])
    a.set_ylim(-0.46, 1.46)
    a.set_xlabel("Δ intensity")
    div0(a, "x")
    key(a, [("Healthy", BLUE), ("Gingivitis", GOLD)], 0.26, 1.03, space=0.6)
    t = load("saliva_nmr")
    a = p.ax(
        "F",
        (61, 60, 63, 62),
        "Salivary metabolites",
        (27, 10, 4, 13),
        "saliva_nmr",
        "MTBLS16284",
        "The five analytes with the lowest BH q in the 42-analyte pregnancy saliva NMR dataset. Mean differences and 95% intervals compare 41 periodontitis specimens with 23 gingivitis specimens. Measurements use per-analyte rescaling to the unit interval and the submitted chemical identities.",
    )
    z = t.sort_values("fdr").head(5)
    y = np.arange(len(z))[::-1]
    forest(a, y, z, TEAL)
    a.set_yticks(
        y,
        z.feature.replace(
            {
                "Butyric acid": "Butyrate",
                "Isovaleric acid": "Isovalerate",
                "Propionic acid": "Propionate",
            }
        ),
    )
    a.set_xlabel("Δ intensity")
    a.set_xlim(-0.015, 0.295)
    div0(a, "x")
    a.set_xticks([0, 0.1, 0.2])
    a.set_ylim(-0.48, len(z) - 0.52)
    a = p.ax(
        "G",
        (124, 60, 59, 62),
        "Gingival lipids",
        (17, 15, 5, 13),
        "gingiva_lipids",
        "MTBLS4684",
        "Case minus control percentile points for eight classes with at least five labels in 32 specimens per group. Equal label weights are compared with median-centered scores. Only the centered analysis produced BH-significant classes. PE P denotes the plasmalogen class.",
    )
    t = load("gingiva_lipids")
    names = t[t.run == "equal_label"].sort_values("effect").category
    y = np.arange(len(names))
    div0(a, "x")
    for i, (g, c) in enumerate([("equal_label", BLUE), ("centered", RED)]):
        z = t[t.run == g].set_index("category").loc[names]
        a.hlines(y + 0.11 * (1 - 2 * i), 0, z.effect, color=c, lw=0.75)
        dots(a, z.effect, y + 0.11 * (1 - 2 * i), c, 14)
    a.set_yticks(y, names.str.replace("_", " "))
    a.set_xlim(-14, 14)
    a.set_xticks([-10, 0, 10])
    a.set_xlabel("Δ percentile (pp)")
    key(a, [("Label", BLUE), ("Centered", RED)], 0.4, 1.025, space=0.65)
    a = p.ax(
        "H",
        (0, 123, 62, 59),
        "Subgingival plaque",
        (15, 10, 4, 13),
        "oral_microbes",
        "GSE32159",
        "HOMIM case–control differences in 452 bacterial probes across 602 samples. The abscissa uses universal 16S probe normalization, the ordinate within-sample ranks. Colored probes pass BH correction on the rank scale. Donor identity was not resolved.",
    )
    t = load("oral_microbes")
    div0(a)
    for ok, c in [(False, LIGHT), (True, TEAL)]:
        z = t[(t.fdr < 0.05) == ok]
        a.scatter(z.universal_log2, z.rank_difference, color=c, s=7, lw=0, alpha=0.85)
    a.set_xlabel("16S-normalized log2 FC")
    a.set_ylabel("Δ rank (pp)")
    a = p.ax(
        "I",
        (62, 123, 60, 59),
        "Oral fungal diversity",
        (14, 10, 4, 13),
        "oral_fungi oral_fungi_samples",
        "PMC10109505",
        "ITS1 Shannon diversity in seven healthy and 16 oral thrush rinses at the common depth of 43,754 reads. Group means are shown. An exact two-sided label permutation test with 245,157 assignments gave P = 0.000816.",
    )
    t = load("oral_fungi_samples")
    strip(
        a,
        [t[t.arm == g]["Shannon alpha diversity"] for g in ["HC", "OT"]],
        [BLUE, RED],
        ["Healthy", "Thrush"],
        "Shannon index",
        sz=20,
    )
    a = p.ax(
        "J",
        (122, 123, 61, 59),
        "Salivary functions",
        (14, 10, 4, 13),
        "oral_ko oral_ko_check",
        "PMC8418087",
        "Age-adjusted log2 centered log-ratio (CLR) differences for 5,818 KEGG ortholog groups in women with chronic erythematous candidiasis versus controls (12 per group). Replacing zeros with 0.5 or 0.1 of the feature minimum gave no BH discoveries. Each point is a KO. The diagonal indicates equality.",
    )
    t = load("oral_ko").merge(
        load("oral_ko_check"), on="feature", suffixes=("", "2"), validate="1:1"
    )
    low, hi = t[["effect", "effect2"]].values.min(), t[["effect", "effect2"]].values.max()
    a.plot([low, hi], [low, hi], color=INK, lw=0.7)
    a.scatter(t.effect, t.effect2, s=4, c=PURPLE, alpha=0.35, lw=0, rasterized=True)
    a.set_xlabel("Δ CLR (0.5)")
    a.set_ylabel("Δ CLR (0.1)")
    for i, (g, title, legend) in enumerate(
        [
            (
                "GSE352949",
                "Gingival circRNA",
                "Six periodontitis and six healthy gingival specimens. All 13,566 submitted probe identifiers were kept distinct. No probe was treated as equivalent to host-gene expression.",
            ),
            (
                "GSE89081",
                "Crevicular miRNA",
                "Five periodontitis and five healthy crevicular fluid samples. Submitted GenEx values were analyzed for 415 complete probes. The sign describes the reported scale.",
            ),
        ]
    ):
        a = p.ax(
            "KL"[i],
            (61 * i, 183, 61, 59),
            title,
            (13, 10, 4, 13),
            "oral_nc",
            g,
            legend
            + " Welch tests compare case minus control. None passed BH correction at 0.05. Vertical position gives the nominal P value.",
        )
        t = load("oral_nc")
        z = t[t.project == g]
        div0(a, "x")
        if i == 0:
            density(a, z.effect, -np.log10(z.p), 46)
        else:
            a.scatter(z.effect, -np.log10(z.p), s=6, c=PURPLE, alpha=0.73, lw=0)
        a.set_xlabel("Δ reported signal")
        a.set_ylabel("−log10 P")
        a.set_xlim(-3.1, 3.1)
        a.set_ylim(-0.12, 4.5)
        a.set_xticks([-2, 0, 2])
    a = p.ax(
        "M",
        (122, 183, 61, 59),
        "Gingival RNA coverage",
        (14, 15, 4, 13),
        "detected_miRNA detected_circRNA oral_miRNA oral_circRNA",
        "GSE189022",
        "Percentage of submitted features with five or more counts by sample. HC indicates controls, PD− and PD+ periodontitis without and with reported redondovirus infection. Two specimens per stratum. The different analyte panels and depths preclude direct quantitative comparison.",
    )
    for ix, (g, c) in enumerate([("circRNA", BLUE), ("miRNA", RED)]):
        t = load("detected_" + g)
        x = t["sample"].str[0].map({"C": 0, "B": 1, "A": 2}) + 0.13 * (2 * ix - 1)
        dots(a, x, t.covered / t.total_features * 100, c, 20)
    a.set_xticks(np.arange(3), ["HC", "PD−", "PD+"])
    a.set_ylabel("Detected features (%)")
    a.set_ylim(0, 67)
    a.set_xlim(-0.5, 2.5)
    key(a, [("circRNA", BLUE), ("miRNA", RED)], 0.4, 1.025, space=0.65)
    p.save()


if __name__ == "__main__":
    oral_panels()
