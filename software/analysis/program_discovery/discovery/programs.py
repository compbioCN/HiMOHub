from drawlib import *
from contrasts import scores

F = df("factors.tsv")
E = df("effects.tsv")
sets = dict(zip(df("sets.tsv").key, df("sets.tsv").genes))
focus = [
    ("218acb_blood", "T", 8, "T_IFN"),
    ("218acb_blood", "MonoMac", 3, "M_IFN"),
    ("0e5c75_ileum", "Epithelial", 5, "E_DUOX"),
    ("37a17b_cortex", "Microglia", 2, "G_CCL3"),
    ("37a17b_cortex", "Astrocyte", 2, "A_SOCS"),
]
names = ["T", "MonoMac", "Epithelial", "Microglia", "Astrocyte"]
cols = [PURPLE, BLUE, RED, TEAL, PAL[3]]


def values(v):
    return v[["beta", "lo", "hi"]].values


def multiple(a, e, ps, labels, lab="Difference (SD)"):
    line(a, True)
    for j, (c, k, col) in enumerate([("T", "T_IFN", PURPLE), ("MonoMac", "M_IFN", BLUE)]):
        u = at(e[(e.cluster == c) & (e.signature == k)], ps)
        for i, (b, l, h) in enumerate(values(u)):
            a.plot([l, h], [i + j * 0.31] * 2, c=col, lw=1.05)
            a.plot(b, i + j * 0.31, "o", color=col, ms=3.7)
    a.set_yticks(np.arange(len(ps)) + 0.155, labels)
    a.set_ylim(len(ps) - 0.2, -0.56)
    a.set_xlabel(lab)
    simpl(a, ("left",))
    a.xaxis.set_major_locator(MaxNLocator(4))


def f2():
    p = Page("F2", 235)
    a = p.panel("A", (0, 0, 62, 61), "Consensus factors", (24, 10, 3, 4))
    r = F.assign(lin=F.cluster.str.split(".").str[0]).groupby("lin").size().nlargest(9)
    hbar(
        a,
        r.index.str.replace("Oligodendrocyte", "Oligodend."),
        r.values,
        colors=[LINE.get(k, BLUE) for k in r.index],
        ext=1.48,
    )
    a = p.panel("B", (62, 0, 59, 61), "Factor weights", (19, 10, 4, 12))
    y = []
    lst = ["IFI27", "USP18", "IFIT3", "MX1", "SIGLEC1", "OAS1", "CXCL5", "DUOX2", "CCL3", "SOCS3"]
    for proj, c, j, k in focus:
        q = F[(F.p == proj) & (F.cluster == c) & (F.j == j)].iloc[0]
        v = dict(zip(q.members.split("|"), map(float, q.weights.split("|"))))
        y.append([v.get(g, 0) / max(v.values()) for g in lst])
    M = pd.DataFrame(np.array(y).T, index=lst, columns=["T", "M", "E", "G", "A"])
    M.to_csv("viz/loadings.tsv", sep="\t")
    dots(a, M, M.values, seq, maxs=66)
    a.set_xticks(range(5), M.columns, rotation=0, ha="center")
    key(p, (94, 54, 18, 1.5), seq, [0, 1])
    a = p.panel("C", (121, 0, 62, 61), "Blood gene overlap", (21, 11, 5, 12))
    r = df("matches.tsv")
    test = blood[1:] + ["0e5c75_blood"]
    m = (
        r[r.name.isin(["218acb_blood__T__8", "218acb_blood__MonoMac__3"])]
        .pivot(index="test", columns="cluster", values="overlap")
        .loc[test, ["T", "MonoMac"]]
    )
    m.index = bloodlab[1:] + ["CD"]
    grid(a, m, [0, 24], seq, True, 0)
    a = p.panel("D", (0, 61, 61, 57), "Myeloid IFN in SLE", (19, 10, 4, 13))
    e = (
        E[(E.p == blood[0]) & (E.signature == "M_IFN")]
        .set_index("cluster")
        .loc[["MonoMac.01", "MonoMac.06", "MonoMac.07", "MonoMac.04", "MonoMac.05", "MonoMac.11"]]
    )
    fit(
        a,
        ["M.01", "M.06", "M.07", "M.04", "M.05", "M.11"],
        values(e),
        [BLUE, BLUE, TEAL, TEAL, TEAL, TEAL],
    )
    a = p.panel("E", (61, 61, 59, 57), "CD8 T cells in SLE", (13, 10, 3, 13))
    z = eligible(scores())
    sub = z[z.p.eq(blood[0])]
    v = [
        sub.loc[sub.cluster.eq(k) & sub.dx.eq(g), "T_IFN"]
        for k in ["T.05", "T.07"]
        for g in ["Ref", "01.02"]
    ]
    box(a, v, ["", "", "", ""], [BLUE, RED] * 2, "IFN score")
    a.set_xticks([0.5, 2.5], ["GZMK", "FGFBP2"])
    a.set_ylim(top=a.get_ylim()[1] * 1.3)
    legend(a, ["Ref.", "SLE"], [BLUE, RED], "upper center", 2)
    a = p.panel("F", (120, 61, 63, 57), "Ileal epithelium in CD", (17, 10, 5, 13))
    e = (
        E[(E.p == "0e5c75_ileum") & (E.signature == "E_DUOX")]
        .set_index("cluster")
        .loc[["Epithelial", "Epithelial.10", "Epithelial.11", "Epithelial.30"]]
    )
    fit(a, ["All", "MUC2", "FABP2", "POU2F3"], values(e), RED)
    a = p.panel("G", (0, 118, 66, 59), "Cortical programs", (21, 10, 4, 12))
    e = df("cortex.tsv")
    e = e[e.age.eq(0)]
    fit(
        a, ["AD glia", "PD glia", "AD astro.", "PD astro."], values(e), [TEAL, TEAL, PAL[3], PAL[3]]
    )
    a = p.panel("H", (66, 118, 55, 59), "Subtype gain", (16, 10, 4, 13))
    z = df("subtype_cv.tsv")
    z["gain"] = (z.broad - z.fine) * 100
    y = z.groupby(["lineage", "cluster"]).gain.mean().reset_index()
    line(a, True)
    for j, (c, col) in enumerate(zip(names, cols)):
        vals = y[y.lineage == c].gain.values
        a.scatter(
            vals, j + np.linspace(-0.18, 0.18, len(vals)), s=15, c=col, edgecolor="white", lw=0.3
        )
    a.set_yticks(range(5), ["T", "M", "E", "G", "A"])
    a.set_ylim(4.6, -0.6)
    simpl(a, ("left",))
    a.set_xlabel("Loss reduction (pp)")
    a = p.panel("I", (121, 118, 62, 59), "Tissue transfer", (19, 10, 5, 12))
    e = at(
        E[E.signature.eq("E_DUOX") & E.cluster.eq("Epithelial")],
        [
            "0e5c75_ileum",
            "5e9d99_ileum",
            "fe4b89_ileal_epithelium",
            "8e47ed_ileal_mucosa",
            "9fcb0b_gingiva",
            "b0ef44_skin",
            "9f2226_lung",
        ],
    )
    fit(
        a,
        ["CD 1a", "CD 1b", "CD 2", "CD 3", "Gingiva", "Skin", "CF lung"],
        values(e),
        [RED, RED, BLUE, BLUE, PURPLE, PURPLE, PURPLE],
    )
    a = p.panel("J", (0, 177, 89, 58), "Blood IFN effects", (18, 10, 4, 12))
    multiple(a, E, blood, bloodlab)
    legend(a, ["T", "MonoMac"], [PURPLE, BLUE], "upper left", 2, bbox_to_anchor=(0.34, 1.235))
    a = p.panel("K", (90, 177, 93, 58), "Antibody classification across libraries", (28, 10, 4, 12))
    u = df("../clinical/derived/cite_auc.tsv")
    u = u[u.features == "all"]
    for j, (nm, h) in enumerate(u.groupby("contrast")):
        a.scatter(
            h.auroc,
            j + np.random.default_rng(924 + j).uniform(-0.21, 0.21, len(h)),
            color=PAL[[7, 4, 0, 3][j]],
            s=12,
            lw=0,
        )
        a.plot([h.auroc.median()] * 2, [j - 0.32, j + 0.32], c="black")
    a.set_yticks(range(4), u.groupby("contrast").size().index)
    a.set_ylim(3.5, -0.5)
    a.set_xlabel("Held-out library AUROC")
    a.xaxis.set_major_locator(MaxNLocator(5))
    simpl(a, ("left",))
    details(
        p,
        [
            (
                "program discovery NMF",
                "factors.tsv",
                "Counts of newly fitted factors in the nine most represented lineages. A factor is a candidate component of donor pseudobulk variation. Recurrent components across studies have not been collapsed in these totals.",
            ),
            (
                "program discovery NMF",
                "viz/loadings.tsv",
                "Selected genes in five programs. T and M are the T and monocyte/macrophage IFN programs in SLE blood. E is the CXCL5 and DUOX2 program in ileum. G and A are CCL3 microglial and SOCS3 astrocyte programs in cortex. Size and color give loadings relative to the largest among 30 genes per program. No dot means outside the top 30.",
            ),
            (
                "Independent NMF fits",
                "matches.tsv",
                "Largest intersection with the 30 leading IFN genes from SLE in each other blood source for the same lineage. RA 1 and RA 2 use 789ad8 and d18736. Zero is an observed lack of overlap.",
            ),
            (
                "SLE blood",
                "effects.tsv",
                "Case minus reference difference in myeloid IFN score by subtype, in SD with HC3 95% intervals. M.01 and M.06 are VCAN and CDKN1C monocytes. M.07 is an interferon-high subtype. Full identifiers have the MonoMac prefix.",
            ),
            (
                "SLE blood",
                "scores.tsv.gz",
                "Each dot represents one donor with sufficient T.05 or T.07 cells. Scores average log2(1 + CPM) across the top 30 T IFN genes. Boxes show quartiles and median with 1.5 IQR whiskers.",
            ),
            (
                "IBDverse",
                "effects.tsv",
                "Crohn disease (CD) versus reference in ileal epithelium and three named subtypes. The program was derived within this cohort. Points and intervals follow D.",
            ),
            (
                "Cortical nuclei",
                "cortex.tsv",
                "Joint model of Alzheimer disease (AD) and Parkinson disease (PD) against shared controls. Glia refers to microglial CCL3, astro. to astrocyte SOCS3. Estimates adjusted for age and sex with HC3 intervals.",
            ),
            (
                "Nested NMF",
                "subtype_cv.tsv",
                "Fivefold donor holdout in 26 subtypes. Change in residual energy as a fraction of total energy in percentage points (pp), broad basis minus subtype basis. Both models use rank five and the same gene space. Letters follow B.",
            ),
            (
                "Epithelial models",
                "effects.tsv",
                "Ileal epithelial score projected into additional sources. CD 1a and 1b share the IBDverse source group. CD 2 and CD 3 are separate projects. Other rows compare periodontitis, atopic dermatitis and cystic fibrosis with local references. Intervals follow D.",
            ),
            (
                "Blood models",
                "effects.tsv",
                "Within each blood dataset, standardized differences in the two SLE IFN programs with HC3 95% intervals. JDM denotes juvenile dermatomyositis. The final dataset carries a metabolic liver disease label. RA numbering follows C.",
            ),
            (
                "GSE345981",
                "../clinical/derived/cite_auc.tsv",
                "Surface protein discrimination of RNA-defined classes. Dots are held-out libraries and black lines are medians. Models use 41 non-isotype antibodies and require ten cells per class in the test library. The holdout is by library.",
            ),
        ],
    )


if __name__ == "__main__":
    f2()
