from panels import *

GEO = "GEO GSE294965"
mnps = "Mononuclear phagocytes (MNPs) comprise macrophages, monocytes and dendritic cells."
roi = "The same field is shown in A–C. The indexed glomerular region contained the most eligible focal cells among lupus nephritis samples. Each point is a Xenium cell. "


def km(ax, stratum="All", reg="Glom"):
    t = load("kidney_effects")
    t = t[(t.stratum == stratum) & (t.region == reg) & (t.feature != "myeloid")]
    div0(ax, "x")
    y = np.arange(5)[::-1]
    for i, c in enumerate([BLUE, RED]):
        z = t[t.adjust_for_fraction == i]
        forest(ax, y + 0.155 * (1 - 2 * i), z, c, var="beta", ms=15)
    ax.set_yticks(y, z.feature)
    ax.set_ylim(-0.55, 4.55)
    ax.set_xlim(left=min(-0.25, t.lo.min() - 0.12))
    ax.set_xlabel("Difference in log2 FC" if reg == "Interaction" else "LN vs control (log2 FC)")
    key(ax, [("Base", BLUE), ("+ MNPs", RED)], x=0.42, y=1.025)


def spatial_main():
    p = Sheet("F4", height=246)
    z = load("glomerulus_roi")
    a = p.ax(
        "A",
        (0, 0, 117, 67),
        "Lupus nephritis",
        (2, 6, 60, 10),
        "glomerulus_roi",
        GEO,
        roi.replace("in A–C", "twice")
        + mnps
        + " The left map shows the main glomerular populations. On the right, C1Q+ denotes any C1QB or C1QC transcript within the cell boundary. The scale bar marks 100 µm in both fields.",
    )
    for i, ax in enumerate([a, p.sub((60, 6, 55, 51))]):
        ax.set(xlim=(-270, 270), ylim=(270, -270))
        ax.set_aspect("equal")
        ax.axis("off")
        ax.scatter(z.x, z.y, c=LIGHT, s=5, linewidths=0)
        if i == 0:
            field = z.type
            cats = [
                ("Endothelial", "Endothelium", TEAL),
                ("Mesangial", "Mesangial", PURPLE),
                ("Podocyte", "Podocytes", BLUE),
                ("Myeloid", "MNPs", RED),
            ]
        else:
            field = (z.C1QB + z.C1QC).gt(0).astype(int) + 2 * z.myeloid.astype(int)
            cats = [(1, "C1Q+ non-MNP", GOLD), (2, "C1Q− MNP", BLUE), (3, "C1Q+ MNP", RED)]
        for v, n, c in cats:
            q = z[field == v]
            ax.scatter(q.x, q.y, s=9 if i == 0 else 13, c=c, linewidths=0)
        key(ax, [(n, c) for _, n, c in cats], 0.5, -0.012, 2, loc="upper center", space=0.55)
        ax.add_patch(mpl.patches.Rectangle((-270, 190), 145, 80, color="white", alpha=0.95, lw=0))
        ax.plot([-250, -150], [252, 252], color="black", lw=1.6)
        ax.text(-200, 244, "100 µm", va="bottom", ha="center")
    a = p.ax(
        "B",
        (117, 0, 66, 67),
        "Glomerular RNA",
        (13, 15, 4, 13),
        "kidney_cross",
        GEO + " and GSE263909",
        "Harmonized Xenium and GeoMx contrasts cover 355 shared genes in 19 vs six and four vs four specimens. Red marks 21 directionally concordant hits with study-specific FDR below 0.05 on each platform. Purple marks the two discordant hits.",
    )
    t = load("kidney_cross")
    ok = (t.fdr_Xenium < 0.05) & (t.fdr_DSP < 0.05)
    discord = t.effect_Xenium * t.effect_DSP < 0
    div0(a)
    a.scatter(t.effect_Xenium, t.effect_DSP, color=PAL[15], s=5, lw=0)
    for h, c in [(ok & ~discord, RED), (ok & discord, PURPLE)]:
        dots(a, t.effect_Xenium[h], t.effect_DSP[h], c, 14)
    key(a, [("Same (21)", RED), ("Opposite (2)", PURPLE)], x=0.41, y=1.03)
    a.set_xlabel("Xenium log2 FC")
    a.set_ylabel("GeoMx log2 FC")
    a.set_xticks([-2, 0, 2, 4])
    a.set_ylim(-1.2, 3.1)
    for g, xy in [("C1QB", (-1.05, 2.5)), ("C1QC", (-1.05, 1.95))]:
        pt = t.set_index("gene").loc[g]
        a.annotate(
            g,
            (pt.effect_Xenium, pt.effect_DSP),
            xytext=xy,
            ha="center",
            va="center",
            arrowprops=dict(arrowstyle="-", lw=0.55, shrinkB=3),
        )
    a = p.ax(
        "C",
        (0, 68, 71, 56),
        "Neighborhoods (%)",
        (24, 9, 3, 8),
        "niche_centers",
        GEO,
        "The 16 nearest cells within the same annotated glomerular region were clustered by cellular composition with inverse specimen-size weights. Rows give the mean percentage of each type in each neighborhood class. N4 is rich in MNPs.",
    )
    t = load("niche_centers").set_index("niche").T
    heat(
        a,
        t.values * 100,
        ["N1", "N2", "N3", "N4", "N5"],
        [
            "Podocyte",
            "Parietal",
            "Mesangial",
            "Endothelial",
            "MNP",
            "Lymphoid",
            "Stromal",
            "Tubular",
            "Minor types",
        ],
        maxv=78,
    )
    a = p.ax(
        "D",
        (71, 68, 61, 56),
        "Cell neighborhoods",
        (14, 12, 3, 8),
        "niche_fractions niche_activity",
        GEO,
        "Each point is the fraction of focal cells assigned to one neighborhood class in one of 19 LN or six control specimens. Black segments mark medians. All five fractions within a specimen sum to one.",
    )
    t = load("niche_fractions")
    y = np.arange(5)
    for ix, (gp, c) in enumerate([("Cntrl", BLUE), ("SLE", RED)]):
        zz = t[t.group == gp]
        for i in y:
            vv = zz[str(i)] * 100
            xt = i + 0.16 * (2 * ix - 1)
            dots(a, xt + rng.uniform(-0.098, 0.098, len(vv)), vv, c, 11, alpha=0.85)
            a.plot([xt - 0.13, xt + 0.13], [vv.median()] * 2, color="black", lw=1.3, zorder=5)
    a.set_xticks(y, ["N1", "N2", "N3", "N4", "N5"])
    a.set_ylabel("Focal cells (%)")
    a.set_ylim(-5, 104)
    key(a, [("Control", BLUE), ("LN", RED)], y=1.005)
    a = p.ax(
        "E",
        (132, 68, 51, 56),
        "C1Q in MNPs",
        (14, 10, 4, 10),
        "renal_units",
        GEO,
        "Proportion of MNPs with ≥1 C1QB or C1QC transcript in each glomerular specimen. Horizontal segments indicate the group mean. Control (n = 6) and LN (n = 19) means were 1.9% and 30.6%.",
    )
    t = load("renal_units").query('cell=="MNP" and region=="Glom"')
    strip(
        a,
        [100 * t.loc[t.group == g, "detected"] for g in ["Cntrl", "SLE"]],
        [BLUE, RED],
        ["Control", "LN"],
        "C1Q+ MNPs (%)",
        sz=17,
    )
    a.set_ylim(-4, 58)
    a = p.ax(
        "F",
        (0, 125, 69, 61),
        "Glomerular RNA change",
        (18, 15, 4, 13),
        "renal_decompose renal_units",
        GEO,
        "Each positive LN minus control difference is split by changes in lineage RNA shares (mix), within-MNP abundance and abundance within other lineages. CPM uses the 480-gene panel. Lineage rates are weighted by their RNA contributions within each group. C1Q is C1QB plus C1QC. For this sum, the mixture accounts for 30.9% of the change and MNP expression for 42.1%.",
    )
    v = (
        load("renal_decompose")
        .query("model=='main'")
        .pivot(index="gene", columns="term", values="effect")
        .loc[["C1Q", "C1QB", "C1QC", "C5AR1", "FCER1G", "ITGB2", "LYZ", "TYROBP"]]
    )
    y = np.arange(len(v))[::-1]
    base = 0
    for w, c in [(v.Composition, GOLD), (v.Myeloid_state, RED), (v.State - v.Myeloid_state, TEAL)]:
        a.barh(y, w, height=0.69, left=base, color=c)
        base += w
    a.set_yticks(y, v.index)
    a.set_xlabel("Δ panel CPM")
    a.set_xticks([0, 1500, 3000])
    key(a, [("Mix", GOLD), ("MNP", RED), ("Other", TEAL)], 0.39, 1.02, ncol=3, space=0.6)
    a = p.ax(
        "G",
        (69, 125, 60, 61),
        "C1Q across regions",
        (19, 14, 4, 13),
        "renal_units renal_effects",
        GEO,
        "LN versus control differences in log2 C1QB plus C1QC per 100,000 panel counts with 0.5 added to the numerator. Batch-adjusted models use specimens with at least ten cells per subset. Bars show HC3 95% intervals with a t reference. Glom and peri denote glomerular and periglomerular areas. MAC, Mono and MDC follow author labels.",
    )
    t = load("renal_effects").query("model=='batch' and threshold==10 and gene=='C1Q'")
    labs = ["Whole", "MNP", "MAC", "Mono", "MDC", "Rest"]
    y = np.arange(len(labs))[::-1]
    for i, (reg, c) in enumerate([("Glom", BLUE), ("Peri", PAL[3])]):
        w = t[t.region == reg].set_index("cell").loc[labs]
        forest(a, y + 0.15 * (1 - 2 * i), w, c, "beta", 15)
    a.set_yticks(y, ["All", "MNP", "MAC", "Mono", "MDC", "Non-MNP"])
    a.set_ylim(-0.6, 5.6)
    a.set_xlabel("LN vs control (log2 FC)")
    a.set_xlim(-0.3, 5)
    div0(a, "x")
    key(a, [("Glom", BLUE), ("Peri", PAL[3])], 0.36, 1.01)
    a = p.ax(
        "H",
        (129, 125, 54, 61),
        "Non-MNP C1Q",
        (13, 10, 4, 13),
        "away renal_local",
        GEO,
        "Non-MNP glomerular C1Q after successively removing cells within 10, 20, 30 or 50 µm of a C1Q+ MNP in the same glomerulus. The shaded band gives 95% HC3 intervals for the batch-adjusted LN contrast. The same 25 specimens contribute at each distance. This control cannot rule out boundary assignment errors.",
    )
    t = load("away").query('gene=="C1Q"')
    a.fill_between(t.cutoff, t.lo, t.hi, color=PURPLE, alpha=0.21, lw=0)
    a.plot(t.cutoff, t.beta, "o-", color=PURPLE)
    a.set_xticks(t.cutoff)
    a.set(xlabel="Exclusion radius (µm)", ylabel="LN vs control (log2 FC)", ylim=(-0.1, 3.4))
    div0(a, "y")
    order = ["T_IFN", "M_IFN", "M_IL6", "T_cycle", "E_DUOX", "G_CCL3", "A_SOCS"]
    labels = ["T IFN", "M IFN", "M IL6", "T cycle", "E DUOX", "G CCL3", "A SOCS"]
    a = p.ax(
        "I",
        (0, 187, 82, 59),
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
    t = (
        load("program_pairs")
        .query('program=="T_IFN"')
        .rename(columns={"cohort": "model", "ref": "0", "case": "1"})
    )
    a = p.ax(
        "J",
        (82, 187, 51, 59),
        "Psoriasis skin",
        (13, 9, 5, 9),
        "program_pairs program_spatial atlas_sets",
        "GSE206391 and GSE202011",
        "All eight paired biopsies had higher T IFN in lesions. PsO-1 and PsO-2 correspond to GSE206391 and GSE202011. Exact P values were 0.25 and 0.0625.",
    )
    for m, c in [("PsO-1", BLUE), ("PsO-2", RED)]:
        pair(a, t[t.model == m], c)
    a.set_xlim(-0.22, 1.22)
    a.set_xticks([0, 1], ["Nonlesion", "Lesion"])
    a.set_ylabel("T IFN score")
    a.set_ylim(2.25, 5.35)
    key(a, [("PsO-1", BLUE), ("PsO-2", RED)], x=0, y=1, ncol=1, loc="upper left")
    a = p.ax(
        "K",
        (133, 187, 50, 59),
        "Salivary glands",
        (13, 10, 4, 12),
        "program_pairs program_spatial atlas_sets",
        "CELLxGENE 00ba8341-48ec-4e4e-bb56-be0dd2dd7913",
        "Within 18 salivary gland donors with Sjögren disease, 15 showed higher T IFN scores in immune-rich regions. The mean paired difference was 0.417 log2 score units, exact P = 0.00162 and BH q = 0.0267 across 33 spatial program tests.",
    )
    pair(a, t[t.model == "SS"], TEAL)
    a.set_xticks([0, 1], ["Low", "High"])
    a.set_xlim(-0.2, 1.2)
    a.set_ylabel("T IFN score")
    a.set_xlabel("Immune score")
    p.save()


def spatial_controls():
    rng.bit_generator.state = np.random.default_rng(2481).bit_generator.state
    p = Sheet("S5", height=246)
    t = load("pseudospots").query("method=='NNLS' and type=='Myeloid'")
    a = p.ax(
        "A",
        (0, 0, 76, 52),
        "MNP fraction in pseudospots",
        (15, 9, 5, 13),
        "pseudospots",
        GEO,
        "Each of 2,463 pseudospots contains 30 proximal cells. Reference profiles exclude the entire test specimen. Weighted nonnegative least squares estimates cell fractions using all 480 genes. The diagonal shows equality.",
    )
    a.scatter(100 * t.observed, 100 * t.predicted, s=6, c=TEAL, alpha=0.3, lw=0, rasterized=True)
    a.plot([0, 75], [0, 75], color="black", lw=0.8)
    a.set(xlim=(-2.5, 75), ylim=(-2.5, 75), xlabel="Observed (%)", ylabel="Predicted (%)")
    a = p.ax(
        "B",
        (76, 0, 107, 52),
        "Reference sensitivity",
        (26, 14, 4, 13),
        "mapping_mae",
        GEO,
        "Median of the specimen-specific mean absolute errors after holding out each specimen. Masking removes C1QB, C1QC, FCER1G, TYROBP and LAPTM5 from fitting. The unweighted fit uses every gene.",
    )
    v = (
        load("mapping_mae")
        .pivot_table("ae", "type", "method", aggfunc="median")
        .sort_values("NNLS", ascending=False)
        * 100
    )
    y = np.arange(len(v))
    c = [BLUE, RED, TEAL]
    s = ["NNLS", "Masked", "Unweighted"]
    a.hlines(y, 0, v.max(axis=1), color=LIGHT, lw=1.0)
    for i, k in enumerate(s):
        dots(a, v[k], y + 0.15 * (i - 1), c[i], 15)
    a.set_yticks(y, [{"Myeloid": "MNP", "Other": "Minor types"}.get(vv, vv) for vv in v.index])
    a.set_xlim(0, 15.3)
    a.set_xlabel("Mean absolute error (percentage points)")
    key(a, list(zip(["Weighted", "Masked", "Unweighted"], c)), x=0.45, ncol=3)
    a = p.ax(
        "C",
        (0, 52, 65, 49),
        "MNP adjacency",
        (14, 10, 4, 12),
        "neighbor_tests",
        GEO,
        "For each specimen containing ten or more MNPs, the fraction of their eight nearest neighbors that were also MNPs was compared to 499 within-region label permutations. Each point represents one specimen. The diagonal indicates the permutation mean.",
    )
    t = load("neighbor_tests")
    z = t.query("k==8 and density_matched==0")
    for gp, c in [("Cntrl", BLUE), ("SLE", RED)]:
        v = z[z.group == gp]
        dots(a, v.expected * 100, v.observed * 100, c, 22)
    hi = max(z.observed.max(), z.expected.max()) * 100 + 2
    a.plot([0, hi], [0, hi], lw=0.8, color=INK)
    a.set_xlim(-1, hi)
    a.set_ylim(-1, hi)
    a.set_xlabel("Expected (%)")
    a.set_ylabel("Observed (%)")
    key(a, [("Control", BLUE), ("LN", RED)], 0.03, 0.98, 1, loc="upper left")
    a = p.ax(
        "D",
        (65, 52, 58, 49),
        "Spatial scale",
        (14, 10, 4, 12),
        "neighbor_tests",
        GEO,
        "The observed minus expected MNP neighbor fraction across four sizes of the local graph. Points represent group medians and bands show the interquartile range among specimens.",
    )
    for gp, c in [("Cntrl", BLUE), ("SLE", RED)]:
        xx = np.arange(4)
        zz = (
            t[(t.group == gp) & (t.density_matched == 0)]
            .groupby("k")
            .excess.quantile([0.25, 0.5, 0.75])
            .unstack()
            * 100
        )
        a.fill_between(xx, zz[0.25], zz[0.75], color=c, alpha=0.2, lw=0)
        a.plot(xx, zz[0.5], c=c, marker="o")
    a.set_xticks(xx, zz.index)
    a.set_xlabel("Neighbors")
    a.set_ylabel("Excess (pp)")
    div0(a, "y")
    a = p.ax(
        "E",
        (123, 52, 60, 49),
        "Density control",
        (14, 10, 4, 12),
        "neighbor_tests",
        GEO,
        "The same eight-neighbor excess is compared before and after restricting permutations to cells with comparable eight-neighbor indegree in the same annotated region. Each point represents one specimen.",
    )
    w = (
        t.query("k==8")
        .pivot(index=["unit", "group"], columns="density_matched", values="excess")
        .reset_index()
    )
    for gp, c in [("Cntrl", BLUE), ("SLE", RED)]:
        v = w[w.group == gp]
        dots(a, v[0] * 100, v[1] * 100, c, 22)
    a.plot([-2, 18], [-2, 18], lw=0.8, color=INK)
    a.set_xlabel("Region only (pp)")
    a.set_ylabel("Density matched (pp)")
    a.set_xlim(-2.2, 18)
    a.set_ylim(-2.2, 18)
    a.set_xticks([0, 5, 10, 15])
    a = p.ax(
        "F",
        (0, 101, 62, 48),
        "Shared batch",
        (18, 15, 4, 12),
        "kidney_effects",
        GEO,
        "Glomerular log2 fold changes from the shared batch only, using 16 LN and six control specimens. Models use LN status alone or with MNP fraction. Intervals use HC3 standard errors and a t reference.",
    )
    km(a, "Batch 0")
    a = p.ax(
        "G",
        (62, 101, 121, 48),
        "Specimen-specific permutation intervals",
        (15, 9, 3, 12),
        "neighbor_null neighbor_tests",
        GEO,
        "Eight-neighbor fractions for six control and 18 LN specimens, ordered by the expected fraction within each group. Bars are central 95% intervals from 499 permutations within glomerular regions. Circles show the observed values.",
    )
    x = (
        load("neighbor_null")
        .query("k==8 and density_matched==0 and iter>0")
        .groupby("unit")
        .frequency.quantile([0.025, 0.975])
        .unstack()
    )
    zz = z.join(x, on="unit").sort_values(["group", "expected"])
    xx = np.arange(len(zz)) + 1
    a.vlines(xx, zz[0.025] * 100, zz[0.975] * 100, color=INK, lw=1.35)
    a.scatter(xx, zz.expected * 100, color=INK, marker="_", s=20)
    dots(a, xx, zz.observed * 100, np.where(zz.group == "SLE", RED, BLUE), 18)
    a.axvline(6.5, color="#879CAB", lw=0.7, ls="--")
    a.set_xticks([1, 6, 12, 18, 24])
    a.set_xlim(0.3, 24.7)
    a.set_xlabel("Kidney specimen")
    a.set_ylabel("MNP neighbors (%)")
    key(a, [("Control", BLUE), ("LN", RED)], 0.01, 0.99, loc="upper left")
    a = p.ax(
        "H",
        (0, 149, 66, 48),
        "MNP C1Q by cell count",
        (20, 8, 5, 7),
        "renal_effects",
        GEO,
        "Glomerular LN minus control log2 differences in MNP C1QB plus C1QC. Columns indicate the minimum MNP count. Base adjusts for batch. Mix adjusts additionally for MAC, Mono and MDC fractions in MNPs. Depth adds mean panel depth to the base model. Batch 0 uses the shared batch only.",
    )
    v = (
        load("renal_effects")
        .query("cell=='MNP' and region=='Glom' and gene=='C1Q'")
        .pivot(index="model", columns="threshold", values="beta")
        .loc[["batch", "mix", "depth", "batch0"]]
    )
    heat(a, v.values, ["≥5", "≥10", "≥20"], ["Base", "Mix", "Depth", "Batch 0"], ".2f", 2.5, 4)
    a = p.ax(
        "I",
        (66, 149, 59, 48),
        "Regional contrast",
        (17, 9, 4, 12),
        "renal_effects",
        GEO,
        "LN versus control comparison of within-specimen differences between glomerular and periglomerular C1Q. At least ten cells of the type were required in both regions. Estimates use batch adjustment and HC3 95% intervals. No subset shows a clear difference of regional effects.",
    )
    t = (
        load("renal_effects")
        .query("model=='batch' and threshold==10 and gene=='C1Q' and region=='Contrast'")
        .set_index("cell")
        .loc[["Whole", "MNP", "MAC", "Mono", "MDC"]]
    )
    forest(a, np.arange(5)[::-1], t, PURPLE, "beta", 15)
    div0(a, "x")
    a.set_yticks(np.arange(5)[::-1], ["All", "MNP", "MAC", "Mono", "MDC"])
    a.set_ylim(-0.5, 4.5)
    a.set_xlabel("Δ log2 FC")
    a.set_xticks([-2, 0, 2])
    a = p.ax(
        "J",
        (125, 149, 58, 48),
        "Near C1Q+ MNPs",
        (13, 9, 4, 10),
        "adjacent_donors adjacent",
        GEO,
        "Non-MNP signal per 1,000 panel counts in LN cells with versus without a C1Q+ MNP among eight neighbors, matched by kidney, glomerulus, cell identity and MNP neighbor count. The horizontal lines are means across 18 specimens. Exact sign flips followed by BH across 165 tests gave q = 0.076 for C1Q and 0.045 for C1QC.",
    )
    t = load("adjacent_donors").query("model=='matched' and target=='Total'")
    strip(
        a,
        [t[t.gene == g]["diff"] for g in ["C1QB", "C1QC", "C1Q"]],
        [TEAL, PURPLE, RED],
        ["C1QB", "C1QC", "Sum"],
        "Δ per 1,000",
        sz=12,
    )
    div0(a, "y")
    grid = load("skin_grid")
    a = p.ax(
        "K",
        (0, 197, 78, 49),
        "Psoriasis",
        (1, 11, 40, 9),
        "skin_grid",
        "GSE206391",
        "The largest retained nonlesional and lesional sections from the first psoriasis donor. Colors indicate the SK1 score adjusted for log library size and log detected genes. The bulk SK1 program came from GSE14905 and GSE121212.",
    )
    for i, (ax, status) in enumerate([(a, "reference"), (p.sub((40, 208, 37, 29)), "lesion")]):
        ss = grid[grid.tissue_status == status]
        ss = ss[ss.section == ss.section.value_counts().index[0]]
        im = ax.scatter(
            ss.array_col / 2,
            ss.array_row * np.sqrt(3) / 2,
            s=4.5,
            c=ss.SK1_adj,
            cmap=DIV,
            vmin=-0.5,
            vmax=0.5,
            linewidths=0,
        )
        ax.set_aspect("equal")
        ax.invert_yaxis()
        ax.axis("off")
        ax.text(
            0.5, 1.01, ["Nonlesion", "Lesion"][i], transform=ax.transAxes, ha="center", va="bottom"
        )
    cax = p.sub((22, 238, 34, 1.6))
    cb = p.fig.colorbar(im, cax=cax, orientation="horizontal", ticks=[-0.5, 0, 0.5])
    cb.outline.set_visible(False)
    cb.ax.tick_params(length=1.5, pad=1)
    a = p.ax(
        "L",
        (78, 197, 51, 49),
        "Skin clustering",
        (14, 9, 4, 12),
        "skin_moran",
        "GSE206391",
        "SK1 residual spatial autocorrelation in the original six-neighbor grid. Each point is a mean across duplicate sections from one donor and condition. Three donors had psoriasis and four had atopic dermatitis.",
    )
    zz = (
        load("skin_moran")
        .groupby(["disease_id", "subject", "tissue_status"])
        .i_adjusted.mean()
        .unstack()
        .reset_index()
        .rename(columns={"lesion": "1", "reference": "0"})
    )
    for d, c in [(6.01, RED), (6.02, PURPLE)]:
        pair(a, zz[zz.disease_id == d], c)
    a.set_xlim(-0.2, 1.2)
    a.set_ylim(-0.06, 0.8)
    a.set_xticks([0, 1], ["Nonlesion", "Lesion"])
    a.set_ylabel("Adjusted Moran’s I")
    key(a, [("PsO", RED), ("AD", PURPLE)], 0.02, 0.99, ncol=1, loc="upper left")
    a = p.ax(
        "M",
        (129, 197, 54, 49),
        "Psoriasis imaging",
        (15, 10, 4, 12),
        "spatial_protein",
        "GSE314158",
        "Mean log2 fluorescence intensity in lesional versus nonlesional skin, with 95% intervals from seven pairs. None passed the study-level multiple-testing threshold.",
    )
    v = load("spatial_protein").query(
        'project=="GEO/GSE314158" and scale=="delta_mean_log2_intensity"'
    )
    y = np.arange(3)[::-1]
    forest(a, y, v, PURPLE, ms=23)
    a.set_yticks(y, v.feature)
    a.set_ylim(-0.5, 2.5)
    div0(a, "x")
    a.set_xlabel("Δ log2 intensity")
    a.set_xlim(-0.4, 2.2)
    p.save()


if __name__ == "__main__":
    if "S5" not in sys.argv:
        spatial_main()
    if "F4" not in sys.argv:
        spatial_controls()
