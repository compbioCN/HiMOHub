from panels import *

GEO = "GEO GSE294965"
mnps = "MNPs comprise macrophages, monocytes and dendritic cells."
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
    p = Sheet("F4", height=245)
    z = load("glomerulus_roi")
    for i, (letter, name, legend) in enumerate(
        [
            (
                "A",
                "Lupus nephritis",
                "Anatomical compartments follow the deposited boundaries. The bar spans 100 µm.",
            ),
            (
                "B",
                "Cell identities",
                "Four major populations are highlighted. "
                + mnps
                + " All remaining populations are shown in pale blue.",
            ),
            (
                "C",
                "Complement transcripts",
                "Cells with a total of one or at least two detected C1QB and C1QC transcripts are highlighted. No smoothing was used.",
            ),
        ]
    ):
        ax = p.ax(
            letter, (61 * i, 0, 61, 68), name, (4, 7, 4, 10), "glomerulus_roi", GEO, roi + legend
        )
        ax.set_xlim(-270, 270)
        ax.set_ylim(270, -270)
        ax.set_aspect("equal")
        ax.axis("off")
        ax.scatter(z.x, z.y, c=LIGHT, s=6, linewidths=0)
        tags = []
        if i == 0:
            cats = [("Glom", "Glomerulus", BLUE), ("Peri", "Periphery", PAL[3])]
            field = z.region
        if i == 1:
            cats = [
                ("Endothelial", "Endothelium", TEAL),
                ("Mesangial", "Mesangial", PURPLE),
                ("Podocyte", "Podocytes", BLUE),
                ("Myeloid", "MNPs", RED),
            ]
            field = z.type
        if i == 2:
            cats = [(1, "1 molecule", GOLD), (2, "2 or more", RED)]
            field = (z.C1QB + z.C1QC).clip(upper=2)
        for v, n, c in cats:
            q = z[field == v]
            ax.scatter(q.x, q.y, s=8 if i != 2 else 11, c=c, linewidths=0)
            tags.append((n, c))
        if not i:
            ax.add_patch(
                mpl.patches.Rectangle((-270, 200), 135, 70, color="white", alpha=0.93, lw=0)
            )
            ax.plot([-254, -154], [251, 251], color="black", lw=1.6)
            ax.text(-204, 243, "100 µm", va="bottom", ha="center")
        key(ax, tags, x=0.5, y=-0.01 if i == 1 else -0.045, loc="upper center", space=0.8)
    a = p.ax(
        "D",
        (0, 68, 92, 55),
        "Neighborhood composition (%)",
        (24, 9, 3, 8),
        "niche_centers",
        GEO,
        "The 16 nearest cells within the same annotated glomerular region were clustered by cellular composition with inverse specimen-size weights. Rows give the mean percentage of each type in each neighborhood class. N4 is MNP rich.",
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
        "E",
        (92, 68, 91, 55),
        "Glomerular neighborhoods",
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
    for i, (letter, name, reg, legend) in enumerate(
        [
            ("F", "Glomerular RNA", "Glom", "LN versus control across 19 and six specimens."),
            (
                "G",
                "Regional interaction",
                "Interaction",
                "The glomerular minus periglomerular difference is compared between 18 LN and six control specimens.",
            ),
        ]
    ):
        a = p.ax(
            letter,
            (61 * i, 124, 61, 61),
            name,
            (18, 15, 4, 13),
            "kidney_effects kidney_units",
            GEO,
            legend
            + " Log2 counts per 100,000 with a 0.5 count offset. Linear models account for batch alone or batch and MNP fraction. Bars show 95% HC3 intervals with a t reference. The five genes were selected from cross-platform hits.",
        )
        km(a, reg=reg)
    a = p.ax(
        "H",
        (122, 124, 61, 61),
        "Glomerular platforms",
        (13, 10, 4, 13),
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
    t = (
        load("program_pairs")
        .query('program=="T_IFN"')
        .rename(columns={"cohort": "model", "ref": "0", "case": "1"})
    )
    a = p.ax(
        "I",
        (0, 185, 66, 60),
        "Paired psoriasis biopsies",
        (14, 10, 3, 12),
        "program_pairs program_spatial atlas_sets",
        "GSE206391 and GSE202011",
        "Each line connects nonlesional and lesional specimens from the same participant. The tissue score is mean log2(CPM + 1) for the 30-gene T IFN program from the named atlas. It describes the whole tissue. All three and five paired contrasts were positive. Exact two-sided sign-flip P values are 0.25 and 0.0625.",
    )
    for m, c in [("PsO-1", BLUE), ("PsO-2", RED)]:
        pair(a, t[t.model == m], c)
    a.set_xlim(-0.22, 1.22)
    a.set_xticks([0, 1], ["Nonlesion", "Lesion"])
    a.set_ylabel("T IFN score")
    a.set_ylim(2.25, 5.35)
    key(a, [("GSE206391", BLUE), ("GSE202011", RED)], x=0, y=1, ncol=1, loc="upper left")
    a = p.ax(
        "J",
        (66, 185, 58, 60),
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
    a = p.ax(
        "K",
        (124, 185, 59, 60),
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


def spatial_controls():
    p = Sheet("S5", height=234)
    t = load("pseudospots").query("method=='NNLS' and type=='Myeloid'")
    a = p.ax(
        "A",
        (0, 0, 76, 60),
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
        (76, 0, 107, 60),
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
        (0, 61, 65, 57),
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
        (65, 61, 58, 57),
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
        (123, 61, 60, 57),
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
        (0, 119, 62, 57),
        "Shared batch",
        (18, 15, 4, 12),
        "kidney_effects",
        GEO,
        "Glomerular log2 fold changes from the shared batch only, using 16 LN and six control specimens. Models use LN status alone or with MNP fraction. Intervals use HC3 standard errors and a t reference.",
    )
    km(a, "Batch 0")
    a = p.ax(
        "G",
        (62, 119, 121, 57),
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
    grid = read(
        P / "cohort_inventory/multi/frozen/skin_grid.tsv.gz",
        usecols=["section", "subject", "tissue_status", "array_row", "array_col", "SK1", "SK1_adj"],
    )
    grid = grid[grid.subject == 1]
    save(grid, "skin_grid")
    for i, (status, title) in enumerate(
        [("reference", "SK1 in nonlesional skin"), ("lesion", "SK1 in lesional skin")]
    ):
        a = p.ax(
            "HI"[i],
            (60 * i, 177, 60, 57),
            title,
            (3, 7, 3, 12),
            "skin_grid",
            "GSE206391",
            "The largest section by retained spot count for this condition in the first paired psoriasis donor. SK1 is a separate bulk program learned in GSE14905 and GSE121212. The score is the residual SK1 signal after adjustment for log library size and log detected genes. The color range is fixed across H and I.",
        )
        ss = grid[grid.tissue_status == status]
        ss = ss[ss.section == ss.section.value_counts().index[0]]
        xx = ss.array_col / 2
        yy = ss.array_row * np.sqrt(3) / 2
        im = a.scatter(xx, yy, s=7, c=ss.SK1_adj, cmap=DIV, vmin=-0.5, vmax=0.5, linewidths=0)
        a.set_aspect("equal")
        a.invert_yaxis()
        a.axis("off")
        cax = p.sub((60 * i + 13, 224, 34, 1.6))
        cb = p.fig.colorbar(im, cax=cax, orientation="horizontal", ticks=[-0.5, 0, 0.5])
        cb.outline.set_visible(False)
        cb.ax.tick_params(length=1.5, pad=1)
    a = p.ax(
        "J",
        (120, 177, 63, 57),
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
    p.save()


if __name__ == "__main__":
    if "S5" not in sys.argv:
        spatial_main()
    if "F4" not in sys.argv:
        spatial_controls()
