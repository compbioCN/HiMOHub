from figures import *

p = Page("F2", 247)
fam = df("families.tsv").set_index("family")
m = df("membership.tsv")
ids = ["PF%03d" % i for i in [1, 4, 6, 7, 9, 11, 12, 14, 16, 17, 19, 23, 24, 30, 28, 29]]
ls = "T NK B Plasma DC MonoMac Epithelial Fibroblast Endothelial Mast Microglia Astrocyte Neuron".split()
a = p.panel("A", (0, 0, 103, 81), "Local factors by family and lineage", (19, 10, 1, 21))
t = m.groupby(["family", "lineage"]).block.nunique().unstack().reindex(index=ids, columns=ls)
t.index = fam.loc[ids].lead
dots(a, np.log1p(t), np.sqrt(t.values / t.max().max()), seq, (0, np.log1p(t.max().max())), 83)
key(
    p,
    (74, 1.6, 22, 2),
    seq,
    [0, np.log1p(t.max().max())],
    np.log1p([1, 5, t.max().max()]).tolist(),
    ["1", "5", str(int(t.max().max()))],
)
a = p.panel("B", (103, 0, 80, 81), "Family recurrence", (17, 9, 4, 21))
w = df("refit.tsv")
b = w.groupby(["family", "split"]).jaccard.median().unstack().reindex(ids)
M = fam.loc[ids, ["blocks", "diseases", "tissues", "lineages"]].copy()
M.columns = ["Sources", "Diseases", "Tissues", "Lineages"]
M.index = t.index
grid(a, M, (0, 34), Cmap.from_list("range", ["#f1f6f3", "#88c6c0", TEAL]), True, 48)
a = p.panel("C", (0, 81, 94, 59), "Family stability after refitting", (17, 11, 4, 18))
for j, (k, col) in enumerate([("block", BLUE), ("dx", RED)]):
    vals = [w.jaccard[(w.family == u) & (w.split == k)].values for u in ids[:9]]
    a.boxplot(
        vals,
        positions=np.arange(9) + 0.33 * j - 0.16,
        widths=0.3,
        patch_artist=True,
        boxprops=dict(facecolor=col, linewidth=0.6),
        medianprops=dict(color="black"),
        whiskerprops=dict(lw=0.6),
        capprops=dict(lw=0.5),
        showfliers=True,
        flierprops=dict(marker=".", ms=1.6),
        manage_ticks=False,
    )
a.set_xticks(range(9), t.index[:9], rotation=54, ha="right", rotation_mode="anchor")
a.set(xlim=(-0.6, 8.6), ylim=(-0.04, 1.05), ylabel="Gene Jaccard index")
legend(a, ["Source", "Disease"], [BLUE, RED], loc="lower right", ncol=2, bbox_to_anchor=(1.02, 1))
a = p.panel("D", (94, 81, 89, 59), "Subtype activity", (19, 10, 2, 18))
keys = [
    "T.05",
    "T.07",
    "MonoMac.01",
    "MonoMac.06",
    "MonoMac.07",
    "Epithelial.10",
    "Epithelial.11",
    "Epithelial.03",
]
names = ["GZMK", "FGFBP2", "VCAN", "CDKN1C", "IFIT1", "MUC2", "FABP2", "KRT6A"]
S = pd.read_csv("cluster_score.tsv", sep="\t", index_col=0)
cols = [ids[i] for i in [0, 1, 2, 3, 4, 5, 8, 10, 12, 14]]
U = S[cols].apply(zscore, nan_policy="omit").loc[keys]
U.columns = fam.loc[cols].lead
U.index = names
grid(a, U, [-2, 2], cmap, False, 54)
key(p, (153, 83, 24, 1.8), cmap, [-2, 2], [-2, 0, 2])
Y = df("family_effects.tsv.gz")
a = p.panel("E", (0, 140, 65, 54), "SLE interferon activity", (20, 8, 4, 12))
c = ["T.05", "T.07", "MonoMac.01", "MonoMac.06", "MonoMac.07", "B", "DC", "NK"]
q = (
    Y.query('p=="218acb_blood" and split=="source" and program=="PF004"')
    .set_index("cluster")
    .loc[c]
)
fit(
    a,
    names[:5] + ["B", "DC", "NK"],
    q[["beta", "lo", "hi"]].values,
    [LINE[i.split(".")[0]] for i in c],
    ms=3.8,
)
a = p.panel("F", (65, 140, 62, 54), "T cell interferon activity", (20, 8, 4, 12))
c = [
    "218acb_blood",
    "789ad8_blood",
    "d18736_blood",
    "cdabcf_blood",
    "0e5c75_ileum",
    "5e9d99_ileum",
    "9fcb0b_gingiva",
    "df1edb_labial_gland",
]
v = Y[(Y.split == "disease") & (Y.program == "PF004") & (Y.cluster == "T")].set_index("p").loc[c]
fit(
    a,
    ["SLE", "RA 1", "RA 2", "Sepsis", "CD 1", "CD 2", "Gingiva", "Gland"],
    v[["beta", "lo", "hi"]].values,
    [RED if u < 0.05 else BLUE for u in v.q],
    ms=3.8,
)
a = p.panel("G", (127, 140, 56, 54), "MUC2+ goblet cells", (12, 9, 3, 12))
v = df("epithelial.tsv")
for i, (k, col) in enumerate([("All", TEAL), ("DUOX", RED)]):
    g = (
        v[
            (v.cluster == "Epithelial.10")
            & (v.contrast == "CD")
            & (v.adj == "Markers")
            & (v.score == k)
        ]
        .set_index("p")
        .loc[["0e5c75_ileum", "5e9d99_ileum", "fe4b89_ileal_epithelium"]]
    )
    y = np.arange(3) + 0.27 * (i - 0.5)
    a.hlines(y, g.lo, g.hi, color=col, lw=1.35)
    a.scatter(g.beta, y, c=col, s=16)
a.set_yticks(range(3), ["CD 1", "CD 2", "CD 3"])
a.set(xlabel="Difference (SD)", ylim=(2.58, -1.19), xticks=[-1, 0, 1, 2])
a.axvline(0, ymax=0.77, ls="--", lw=0.65, color="black", zorder=-2)
a.tick_params(axis="y", length=0)
legend(a, ["PF030", "DUOX"], [TEAL, RED], "upper center", 2)
a = p.panel("H", (0, 194, 45, 53), "CD 1 goblet cells", (12, 9, 2, 12))
v = df("epithelial_scores.tsv.gz")
v = v[(v.contrast == "CD") & (v.p == "0e5c75_ileum") & (v.cluster == "Epithelial.10")]
for t, col in [("Ref", BLUE), ("02.01", RED)]:
    w = v[v.dx == t]
    a.scatter(w.All, w.DUOX, color=col, s=6, lw=0, alpha=0.63)
a.set(xlabel="PF030 score", ylabel="DUOX score", ylim=(-0.2, v.DUOX.max() * 1.26))
legend(a, ["Ref", "CD"], [BLUE, RED], "upper center", 2)
a = p.panel("I", (45, 194, 48, 53), "Matched genes", (12, 9, 3, 12))
V = df("refit_test.tsv")
T = V[
    (V.cluster == "T")
    & V.p.isin(["218acb_blood", "0e5c75_ileum", "5e9d99_ileum"])
    & (V.group == "all")
]
for i, r in enumerate(T.itertuples()):
    null = np.load("viz/null_%03d.npy" % r.id)
    u = np.linspace(np.quantile(null, 0.001), np.quantile(null, 0.999), 150)
    y = gaussian_kde(null)(u)
    a.fill_between(u, i - 0.38 * y / y.max(), i + 0.38 * y / y.max(), color=TEAL, alpha=0.8, lw=0)
    a.scatter([r.adj], [i], color=RED, s=18, ec="black", lw=0.35, zorder=4)
a.set_yticks(range(3), ["SLE", "CD 1", "CD 2"])
a.set(xlabel="IFN effect (SD)", ylim=(2.55, -0.55), xticks=[-0.5, 0, 0.5, 1], xlim=(-0.78, 1.56))
a.tick_params(axis="y", length=0)
line(a, True)
a = p.panel("J", (93, 194, 48, 53), "Local contrast", (10, 10, 3, 13))
for j, (nm, col) in enumerate([("0e5c75_ileum", BLUE), ("5e9d99_ileum", RED)]):
    U = (
        V[(V.p == nm) & (V.group == "local")]
        .set_index("cluster")
        .loc[["T", "T.06", "MonoMac", "Epithelial", "Epithelial.10"]]
    )
    y = np.arange(5) + 0.26 * (j - 0.5)
    a.hlines(y, U.low, U.high, color=col)
    a.scatter(U.adj, y, color=col, s=10)
a.set_yticks(range(5), ["T", "T.06", "M", "E", "E.10"])
a.set(xlim=(-0.83, 2.33), xticks=[0, 1, 2], ylim=(4.65, -1.38), xlabel="IFN effect (SD)")
a.tick_params(axis="y", length=0)
a.axvline(0, ymax=0.8, ls="--", lw=0.65, color="black", zorder=-2)
legend(a, ["CD 1", "CD 2"], [BLUE, RED], "upper center", 2)
a = p.panel("K", (141, 194, 42, 53), "Subtype gain", (10, 8, 2, 11))
v = prior("subtype_cv.tsv")
v["delta"] = 100 * (v.broad - v.fine)
w = v.groupby(["lineage", "cluster"]).delta.mean().reset_index()
ls = ["T", "MonoMac", "Epithelial", "Microglia", "Astrocyte"]
line(a)
for i, k in enumerate(ls):
    t = w.delta[w.lineage == k]
    a.scatter(i + np.linspace(-0.19, 0.19, len(t)), t, s=16, color=LINE[k], alpha=0.9)
    a.hlines(t.median(), i - 0.25, i + 0.25, color="black")
a.set_xticks(range(5), ["T", "M", "E", "G", "A"])
a.set_ylabel("Gain (pp)")
details(
    p,
    [
        (
            "Local NMF",
            "membership.tsv",
            "Area and color indicate source groups with an assigned local factor. Rows use the first consensus gene of 16 families. Factors come from 980 eligible lineage or subtype models. Shared marker sets can reflect tissue identity or technical effects.",
        ),
        (
            "Gene families",
            "families.tsv",
            "Distinct source groups, disease tags, tissue labels and parent lineages per family. Models can include control profiles. A disease tag means coverage, without implying differential expression.",
        ),
        (
            "Refitted graphs",
            "refit.tsv",
            "Jaccard overlap of each full gene set with its closest match after rebuilding the graph without one source group (40 folds) or all sources linked to a disease by sample label or project registration (29 folds). Boxes show quartiles, median and 1.5 IQR whiskers. Matching to the full graph measures stability.",
        ),
        (
            "Whole atlas",
            "cluster_score.tsv",
            "Mean cell scores standardized across 258 numbered clusters by family. Shown are T.05, T.07, MonoMac.01, .06, .07 and Epithelial.10, .11 and .03. The mean uses profiles with at least 80% of family genes measured.",
        ),
        (
            "SLE blood",
            "family_effects.tsv.gz",
            "PF004 difference between cases and references. Gene voting excludes the SLE source. Subtype labels follow D. Dots and lines in E–G show donor estimates and HC3 95% intervals. The family graph is fixed for these projections.",
        ),
        (
            "T cell models",
            "family_effects.tsv.gz",
            "PF004 scores after excluding source groups with the test disease tag from gene voting. Red indicates BH q < 0.05 within the disease-exclusion screen. RA 1 and 2 are 789ad8 and d18736. CD 1 and 2 are 0e5c75 and 5e9d99, two projects in the same source group. Gland denotes labial gland.",
        ),
        (
            "Ileal goblet cells",
            "epithelial.tsv",
            "CD versus reference in Epithelial.10. PF030 is the 19-gene RFLNB family. Both gene sets draw on the study collection. This is an exploratory comparison. DUOX denotes the 30-gene CXCL5 and DUOX2 program. Models adjust for available covariates, depth, profile count, goblet and absorptive marker scores. CD 1 and CD 2 share a source group. CD 3 (fe4b89) contributes five cases and 21 references. A fourth series with six donors per arm lacked residual degrees of freedom for this adjustment.",
        ),
        (
            "Ileal goblet cells",
            "epithelial_scores.tsv.gz",
            "Each point gives the paired mean log2(1 + CPM) scores of a donor in CD 1. There are 77 cases and 189 reference donors. The opposing group shifts need not imply direct antagonism within individual cells.",
        ),
        (
            "Refitted PF004",
            "refit_test.tsv",
            "After removing disease-linked sources, the closest family is matched to the original PF004. Red points give T cell case differences adjusted for depth and profile count in addition to the estimable covariates. Each density shows 5,000 size-matched gene sets selected for similar mean, dispersion and detection. Gene correlation is not matched.",
        ),
        (
            "Ileal activity",
            "refit_test.tsv",
            "Inflamed versus uninflamed ileum among patients with CD. The two projects share a source group and are shown separately. Intervals are HC3 95% limits. T.06 denotes LEF1+ T cells, M monocytes and macrophages, E epithelium and E.10 MUC2+ goblet cells. Models use the refitted PF004 and the adjustment in I.",
        ),
        (
            "Nested NMF",
            go + "subtype_cv.tsv",
            "Reduction in held-out residual energy as percentage points of total energy with subtype instead of lineage bases. Each dot averages five donor folds at rank five. T, M, E, G and A denote T cells, myeloid cells, epithelium, microglia and astrocytes. Black bars are medians.",
        ),
    ],
)
