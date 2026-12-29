from common import *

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


def kidney():
    p = Sheet("S5", height=246)
    a = p.ax(
        "A",
        (0, 0, 62, 52),
        "Glomerular niches",
        (1, 7, 1, 11),
        "glomerulus_roi niche_centers",
        GEO,
        "The largest eligible LN glomerular field colored by local neighborhood identity. N4 is enriched for mononuclear phagocytes (MNPs). Neighborhoods use 16 nearest neighbors within the same region.",
    )
    t = load("glomerulus_roi")
    colors = [PURPLE, TEAL, GOLD, RED, BLUE]
    a.set(xlim=(-270, 270), ylim=(270, -270))
    a.set_aspect("equal")
    a.axis("off")
    a.scatter(t.x, t.y, s=3, c=LIGHT, lw=0)
    for j, c in enumerate(colors):
        u = t[t.niche == j]
        a.scatter(u.x, u.y, c=c, s=5, lw=0)
    a.plot([-250, -150], [252, 252], color="black", lw=1.6)
    a.text(-200, 244, "100 µm", va="bottom", ha="center")
    key(
        a,
        list(zip(["N1", "N2", "N3", "N4", "N5"], colors)),
        y=-0.015,
        loc="upper center",
        ncol=5,
        space=0.45,
    )
    a = p.ax(
        "B",
        (62, 0, 66, 52),
        "Neighborhoods (%)",
        (21, 9, 12, 8),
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
        80,
        POS,
    )
    a = p.ax(
        "C",
        (128, 0, 55, 52),
        "Niche shifts",
        (14, 12, 3, 8),
        "niche_fractions niche_activity niche_stats renal_units",
        GEO,
        "Each point is the fraction of focal cells assigned to one neighborhood class in one of 19 LN or six control specimens. Black segments mark medians. All five fractions within a specimen sum to one. The N4 q value is based on all 74,613 label permutations for the shared batch of 16 LN and six reference specimens, with BH across five niches.",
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
        "D",
        (0, 52, 65, 49),
        "MNP adjacency",
        (14, 10, 4, 12),
        "neighbor_tests density_test",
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
        "E",
        (65, 52, 58, 49),
        "Spatial scale",
        (14, 10, 4, 12),
        "neighbor_tests density_test",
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
        "F",
        (123, 52, 60, 49),
        "Density control",
        (14, 10, 4, 12),
        "neighbor_tests density_test",
        GEO,
        "Within LN, the median density-matched excess was 3.77 percentage points. The same eight-neighbor excess is compared before and after restricting permutations to cells with comparable eight-neighbor indegree in the same annotated region. Each point represents one specimen.",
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
        "G",
        (0, 101, 69, 50),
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
        "H",
        (69, 101, 60, 50),
        "Regional C1Q",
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
        "I",
        (129, 101, 54, 50),
        "MNP induction",
        (18, 8, 3, 12),
        "renal_effects",
        GEO,
        "Top seven individual genes by adjusted P in batch-adjusted glomerular MNP models, requiring ten MNPs per specimen. Intervals are HC3 95% t intervals. The screen is restricted to 21 cross-platform hits.",
    )
    z = (
        load("renal_effects")
        .query(
            "model=='batch' and threshold==10 and region=='Glom' and cell=='MNP' and gene not in ('detected','C1Q')"
        )
        .nsmallest(7, "p")
    )
    forest(a, np.arange(7)[::-1], z, RED, "beta")
    a.set_yticks(np.arange(7)[::-1], z.gene)
    div0(a, "x")
    a.set_xlabel("log2 FC")
    a = p.ax(
        "J",
        (0, 151, 62, 47),
        "Shared batch",
        (18, 15, 4, 12),
        "kidney_effects",
        GEO,
        "Glomerular log2 fold changes from the shared batch only, using 16 LN and six control specimens. Models use LN status alone or with MNP fraction. Intervals use HC3 standard errors and a t reference.",
    )
    km(a, "Batch 0")
    a = p.ax(
        "K",
        (62, 151, 121, 47),
        "MNP adjacency by specimen",
        (15, 9, 3, 12),
        "neighbor_null neighbor_tests",
        GEO,
        "Eight-neighbor fractions for six control and 18 LN specimens, ordered by the expected fraction within each group. Bars are central 95% intervals from 499 permutations within glomerular regions. Circles show the observed values. Asterisks mark specimen-specific BH q below 0.05.",
    )
    x = (
        load("neighbor_null")
        .query("k==8 and density_matched==0 and iter>0")
        .groupby("unit")
        .frequency.quantile([0.025, 0.975])
        .unstack()
    )
    zz = (
        load("neighbor_tests")
        .query("k==8 and density_matched==0")
        .join(x, on="unit")
        .sort_values(["group", "expected"])
    )
    xx = np.arange(len(zz)) + 1
    a.vlines(xx, zz[0.025] * 100, zz[0.975] * 100, color=INK, lw=1.35)
    a.scatter(xx, zz.expected * 100, color=INK, marker="_", s=20)
    dots(a, xx, zz.observed * 100, np.where(zz.group == "SLE", RED, BLUE), 18)
    for i, q in enumerate(zz.q):
        if q < 0.05:
            a.text(
                i + 1,
                max(zz[0.975].iloc[i], zz.observed.iloc[i]) * 100 + 1.4,
                "*",
                ha="center",
                va="center",
            )
    a.set_ylim(top=a.get_ylim()[1] + 2)
    a.axvline(6.5, color="#879CAB", lw=0.7, ls="--")
    a.set_xticks([1, 6, 12, 18, 24])
    a.set_xlim(0.3, 24.7)
    a.set_xlabel("Kidney specimen")
    a.set_ylabel("MNP neighbors (%)")
    key(a, [("Control", BLUE), ("LN", RED)], 0.01, 0.99, loc="upper left")
    a = p.ax(
        "L",
        (0, 198, 66, 48),
        "MNP C1Q",
        (20, 8, 13, 7),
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
    heat(a, v.values, ["≥5", "≥10", "≥20"], ["Base", "Mix", "Depth", "Batch 0"], 4, POS, m=2)
    a = p.ax(
        "M",
        (66, 198, 58, 48),
        "C1Q vicinity",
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
    a = p.ax(
        "N",
        (124, 198, 59, 48),
        "Non-MNP C1Q",
        (13, 10, 4, 13),
        "away renal_local",
        GEO,
        "Non-MNP glomerular C1Q after successively removing cells within 10, 20, 30 or 50 µm of a C1Q+ MNP in the same glomerulus. The shaded band gives 95% HC3 intervals for the batch-adjusted LN contrast. P refers to the 50 µm exclusion. The same 25 specimens contribute at each distance. This control cannot rule out boundary assignment errors.",
    )
    t = load("away").query('gene=="C1Q"')
    a.fill_between(t.cutoff, t.lo, t.hi, color=PURPLE, alpha=0.21, lw=0)
    a.plot(t.cutoff, t.beta, "o-", color=PURPLE)
    a.set_xticks(t.cutoff)
    a.set(xlabel="Exclusion radius (µm)", ylabel="LN log2 FC", ylim=(-0.1, 3.4))
    div0(a, "y")
    note(p, "C", "N4 q = 0.192")
    note(p, "D", "LN q < 0.001")
    note(p, "E", "LN q < 0.001")
    note(p, "F", "LN q < 0.001")
    note(p, "H", "q < 0.008")
    note(p, "I", "q < 0.001")
    note(p, "J", "C1Q q < 0.006")
    note(p, "K", "* q < 0.05")
    note(p, "L", "q < 0.024")
    note(p, "M", "C1QC q = 0.045")
    note(p, "N", "P = 0.015")
    p.save()


if __name__ == "__main__":
    kidney()
