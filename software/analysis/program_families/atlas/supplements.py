from support import *

pr = read(audit / "projects.tsv")
sm = read(audit / "summary.tsv")
sc = df(audit / "sc.tsv")
de = orig("de.tsv")
pr["group"] = pr.iloc[:, 1].map(
    dict(zip(sm.iloc[:, 0].tolist()[:3], ["sc/snRNA", "Bulk RNA", "Arrays"]))
)
A = orig("abundance.tsv")
SX = orig("sensitivity.tsv")

F = orig("factors.tsv")
E = orig("effects.tsv")
sets = dict(zip(orig("sets.tsv").key, orig("sets.tsv").genes))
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


def s1():
    p = Page("S1", 247)
    a = p.panel("A", (0, 0, 91, 50), "RNA atlas project selection", (2, 8, 1, 2))
    status = sc.status.value_counts()
    off(a, 88, 40)
    counts = [260, 41, 26, 23, 15, 14]
    assert sum(counts) == len(sc)
    curve = np.linspace(0, 1, 81)
    v = curve**2 * (3 - 2 * curve)
    start = 0
    for i, (n, label, col) in enumerate(
        zip(
            counts,
            ["Named atlas", "Technical hold", "Duplicate", "Secondary", "Context", "Out of scope"],
            [TEAL, BLUE, PURPLE, GOLD, PAL[3], PAL[1]],
        )
    ):
        y0 = 4 + start * 32 / 379
        y1 = y0 + n * 32 / 379
        start += n
        mid = 3.4 + 6.57 * i
        h = 1 + 4 * n / 260
        a.fill_between(
            17 + 36 * curve,
            y0 * (1 - v) + (mid - 0.5 * h) * v,
            y1 * (1 - v) + (mid + 0.5 * h) * v,
            color=col,
            alpha=0.53,
            lw=0,
        )
        a.add_patch(Rectangle((53, mid - 0.5 * h), 1.7, h, fc=col))
        a.text(56, mid, label, va="center")
        a.text(87, mid, str(n), ha="right", va="center", weight="bold")
    a.add_patch(Rectangle((15, 4), 2, 32, fc=BLUE))
    a.text(7, 17, "379", weight="bold", size=11, ha="center")
    a.text(7, 22, "projects", ha="center")
    a = p.panel("B", (92, 0, 91, 50), "Projects sharing a source group", (14, 10, 5, 12))
    ss = sc[sc.status == "included"].groupby("block").size().value_counts().sort_index()
    a.bar(np.arange(len(ss)), ss.values, color=PURPLE, width=0.55)
    a.set_xticks(range(len(ss)), ss.index)
    a.set_ylim(0, max(ss) * 1.23)
    for i, v in enumerate(ss):
        a.text(i, v + 4, str(v), ha="center")
    a.set_xlabel("Projects per group")
    a.set_ylabel("Source groups")
    a = p.panel("C", (0, 50, 91, 53), "Donor codes by tissue", (28, 9, 4, 12))
    names = json.loads((frozen / "categories.json").read_text())
    don = arr("donor") != names["donor"].index("")
    t = arr("tissue")
    ct = np.bincount(t)
    nd = np.bincount(t[don], minlength=len(ct))
    j = [v for v in ct.argsort()[::-1] if names["tissue"][v]][:6]
    nms = [
        {
            "dorsolateral prefrontal cortex": "DLPFC",
            "skin of body": "Skin",
            "pbmc": "PBMC",
            "PBMC": "PBMC",
            "peripheral blood mononuclear cell": "PBMC",
            "subcutaneous adipose tissue": "Adipose",
            "synovial tissue": "Synovium",
        }.get(names["tissue"][v], names["tissue"][v].capitalize())
        for v in j
    ]
    a.barh(range(6), ct[j] / 1e6, color=PAL[1])
    a.barh(range(6), nd[j] / 1e6, color=BLUE)
    a.set_yticks(range(6), nms)
    a.invert_yaxis()
    a.set_xlabel("Profiles (millions)")
    a.tick_params(axis="y", length=0)
    legend(a, ["Linked", "No code"], [BLUE, PAL[1]], "lower right")
    write(dict(tissue=nms, profiles=ct[j], linked=nd[j]), "viz/tissue.tsv")
    a = p.panel("D", (92, 50, 91, 53), "Eligibility (millions of profiles)", (29, 9, 3, 4))
    st = df(audit.parents[1] / "screen_funnel.tsv")
    # Use the actual count at the source metadata gate.
    n = orig_read("sources.tsv").n.astype(int).sum()
    vals = st.profiles.iloc[:4].tolist() + [
        n,
        orig_read("specimens.tsv").n.astype(int).sum(),
        orig_read("viz/used.tsv").n.astype(int).sum(),
    ]
    hbar(
        a,
        [
            "Named",
            "Donor code",
            "Count scale",
            "Case or ref.",
            "Source screen",
            "One visit",
            "In models",
        ],
        np.array(vals) / 1e6,
        colors=[PAL[8]] * 4 + [TEAL, TEAL, PURPLE],
        ext=1.29,
    )
    a = p.panel("E", (0, 103, 91, 51), "Historical bulk references", (31, 9, 3, 4))
    bulk = df(audit / "bulk.tsv")
    freq = bulk.reference_label.value_counts()
    hbar(
        a,
        ["Healthy", "Study control", "Normal", "Baseline", "Adjacent", "Disease-free"],
        freq[
            [
                "明示健康",
                "来源标注对照",
                "来源标注正常",
                "基线或干预前",
                "非病灶或邻近区域",
                "排除目标疾病",
            ]
        ].values,
        colors=[TEAL, BLUE, BLUE, PURPLE, PURPLE, GOLD],
    )
    a = p.panel("F", (92, 103, 91, 51), "Effective sample sizes", (15, 10, 5, 13))
    for mask, lab, color in [
        (de.cluster.str.contains(r"\."), "Subtypes", PURPLE),
        (~de.cluster.str.contains(r"\."), "Broad / total", TEAL),
    ]:
        h = de[mask]
        a.scatter(h.ref, h.case, s=10, c=color, alpha=0.57, lw=0)
    a.plot([5, 485], [5, 485], ls="--", lw=0.8, c="black")
    a.set(
        xscale="log",
        yscale="log",
        xticks=[5, 20, 100, 400],
        yticks=[5, 20, 100, 400],
        xlim=[4, 510],
        ylim=[4, 580],
    )
    a.set_xticklabels([5, 20, 100, 400])
    a.set_yticklabels([5, 20, 100, 400])
    a.minorticks_off()
    a.set_xlabel("Reference donors")
    a.set_ylabel("Case donors")
    legend(a, ["Subtypes", "Broad / total"], [PURPLE, TEAL], "upper left")
    a = p.panel("G", (0, 154, 91, 52), "Bulk assay assignment", (26, 12, 3, 11))
    c = sm.iloc[[1, 2], [1, 5]].astype(int).values
    for i, v in enumerate([0, 1]):
        a.barh(np.arange(2) + 0.31 * (i - 0.5), c[:, v], height=0.26, color=[PAL[1], BLUE][i])
        for j, n in enumerate(c[:, v]):
            a.text(n + 12, j + 0.31 * (i - 0.5), str(n), va="center")
    a.set(
        yticks=[0, 1],
        yticklabels=["Bulk RNA", "Array"],
        xlim=[0, 960],
        ylim=[1.5, -0.64],
        xlabel="Projects",
    )
    a.tick_params(axis="y", length=0)
    legend(a, ["Registered", "Modeled"], [PAL[1], BLUE], "upper left", 2, bbox_to_anchor=(0, 1.20))
    a = p.panel("H", (92, 154, 91, 52), "Outstanding bulk reviews", (30, 9, 3, 4))
    n = (
        pr[pr.group.isin(["Bulk RNA", "Arrays"])]["使用记录"]
        .value_counts()
        .drop(["已有历史比较", "平台改派至芯片"])
    )
    vals = n.iloc[:5].tolist() + [n.iloc[5:].sum()]
    assert sum(vals) == 663
    hbar(
        a,
        ["Design", "Column links", "Platform", "Matrix", "Sample", "Other"],
        vals,
        colors=[BLUE, PAL[8], TEAL, PURPLE, GOLD, PAL[11]],
    )
    finish(
        p,
        [
            (
                "Registry",
                "../../cohort_design/blueprint/audit/sc.tsv",
                "Disposition of 379 scRNA and snRNA registry projects. Ribbon width is proportional to project count at the left. Endpoints are spaced for labeling. The technical category combines container, matrix, scale and droplet review.",
            ),
            (
                "Registry",
                "../../cohort_design/blueprint/audit/sc.tsv",
                "Distribution of the number of contributing projects per conservative source group.",
            ),
            (
                "reference atlas",
                "viz/tissue.tsv",
                "Largest tissue categories with a recorded tissue name. Donor codes are local to source data. DLPFC denotes dorsolateral prefrontal cortex.",
            ),
            (
                "reference atlas",
                "viz/used.tsv",
                "Sequential eligibility for donor analyses. The source screen required count data, a donor and known tissue in candidate projects, excluding annotated post-treatment samples. The final count includes each selected specimen once if it contributed to any fitted model.",
            ),
            (
                "Bulk audit",
                "../../cohort_design/blueprint/audit/bulk.tsv",
                "Six distinct reference definitions in historical bulk comparisons. Disease-free means the specific study diagnosis was excluded.",
            ),
            (
                "Count matrices",
                "de.tsv",
                "Each point represents one comparative donor model. Models share samples. The dashed line indicates equal group sizes.",
            ),
            (
                "Registry",
                "../../cohort_design/blueprint/audit/summary.tsv",
                "Registry labels and historical model platforms are counted separately. For example, GSE127773 was modeled as an array.",
            ),
            (
                "Registry",
                "../../cohort_design/blueprint/audit/projects.tsv",
                "Primary review reason for the 663 bulk or array registrations without a historical model under that registration. Other includes source reuse, scale, species and design restrictions.",
            ),
        ],
    )


def s2():
    p = Page("S2", 246)
    q = orig("viz/quality.tsv")
    items = []
    for j, (k, label, xt, tl) in enumerate(
        [
            ("ng", "Detected genes", [2.5, 3, 3.5, 4], ["316", "1k", "3k", "10k"]),
            ("total", "Library size", [3, 4, 5], ["1k", "10k", "100k"]),
            ("mt", "Mitochondrial fraction", [0, 5, 10, 15, 20], [0, 5, 10, 15, 20]),
        ]
    ):
        a = p.panel("ABC"[j], (61 * j, 0, 61, 57), label, (13, 10, 5, 12))
        for te, c in [("cell", BLUE), ("nucleus", PURPLE)]:
            h = q[(q.measure == k) & (q.technology == te)]
            y = 100 * h.n / h.denom
            a.fill_between(h.x, 0, y, color=c, alpha=0.18)
            a.plot(h.x, y, color=c)
        a.set(
            xticks=xt,
            xticklabels=tl,
            xlabel=["Genes", "Counts", "MT counts (%)"][j],
            ylabel="Profiles per bin (%)",
        )
        a.set_ylim(bottom=0)
        a.yaxis.set_major_locator(MaxNLocator(3))
        a.margins(x=0.025)
        if j == 1:
            legend(a, ["Cells", "Nuclei"], [BLUE, PURPLE], "upper right")
        items.append(
            (
                "reference atlas",
                "viz/quality.tsv",
                [
                    "Detected features per count-scale named profile. Horizontal bins are logarithmic.",
                    "Library totals before remapping genes. Horizontal bins are logarithmic.",
                    "Original mitochondrial fractions in count-scale units with a mitochondrial feature flag. Units lacking that flag are omitted.",
                ][j],
            )
        )
    a = p.panel("D", (0, 57, 61, 60), "MT feature coverage", (14, 10, 4, 12))
    v = orig("viz/mito.tsv")
    pc = (100 * v.mt / v.counts).values
    a.bar(range(2), pc, color=[BLUE, PURPLE], width=0.57)
    a.set_xticks(range(2), ["Cells", "Nuclei"])
    a.set_ylim(0, 120)
    a.set_yticks([0, 50, 100])
    a.set_ylabel("Count profiles (%)")
    for j, n in enumerate(pc):
        a.text(j, n + 3, f"{n:.1f}%", ha="center")
    a = p.panel("E", (61, 57, 61, 60), "GSE118257 review", (13, 10, 4, 12))
    mt = orig("viz/mito_review.tsv.gz")
    r = mt.mt_fraction_geo * 100
    a.hist(
        r.clip(upper=20),
        bins=np.arange(0, 20.51, 0.5),
        color=TEAL,
        edgecolor="white",
        lw=0.25,
        weights=np.ones(len(r)) * 100 / len(r),
    )
    a.axvline(5, c=RED, ls="--")
    a.set_xticks([0, 5, 10, 15, 20], ["0", "5", "10", "15", "20+"])
    a.set_xlabel("Revised MT (%)")
    a.set_ylabel("Nuclei (%)")
    a.text(0.97, 0.88, f"{(r > 5).mean():.1%} > 5%", ha="right", transform=a.transAxes)
    a = p.panel("F", (122, 57, 61, 60), "Matched donors", (14, 10, 4, 12))
    v = orig("viz/tech.tsv")
    for k, c in [("Fibroblast", TEAL), ("Epithelial", RED)]:
        h = v[v.lineage == k]
        for t in h.itertuples():
            a.plot([0, 1], [t.cell, t.nucleus], "-o", lw=0.9, c=c)
    a.set(
        xlim=(-0.25, 1.25),
        xticks=[0, 1],
        xticklabels=["Cell", "Nucleus"],
        ylabel="Lineage share (%)",
        ylim=(0, 112),
    )
    legend(a, ["Fib.", "Epi."], [TEAL, RED], "upper center", 2)
    items.extend(
        [
            (
                "reference atlas",
                "viz/mito.tsv",
                "Fraction of named count profiles in source units with detectable mitochondrial features.",
            ),
            (
                "GSE118257",
                "viz/mito_review.tsv.gz",
                "MT fraction re-read from GEO after accommodating MT. names. Values above 20% are pooled on the right. This audit did not alter the frozen atlas.",
            ),
            (
                "E-MTAB-14039",
                "viz/tech.tsv",
                "Fibroblast and epithelial proportions among named profiles. Lines join the same endometrial donor across assays. Individual biospecimens may differ.",
            ),
        ]
    )
    a = p.panel("G", (0, 117, 75, 63), "Source label agreement", (23, 10, 5, 12))
    v = orig("viz/labels.tsv")
    v["pc"] = 100 * v.agree / v.n
    keys = ["T", "B", "NK", "DC", "MonoMac", "Epithelial", "Fibroblast", "Neuron", "Microglia"]
    for te, c in [("cell", BLUE), ("nucleus", PURPLE)]:
        h = v[(v.technology == te) & (v.n >= 1000)].set_index("type").reindex(keys)
        a.scatter(h.pc, np.arange(len(h)) + 0.1 * (1 if te == "cell" else -1), color=c, s=16)
    a.set_yticks(range(len(keys)), keys)
    a.invert_yaxis()
    a.set(xlim=(68, 102), xticks=[70, 80, 90, 100], xlabel="Agreement (%)")
    a.spines["left"].set_visible(False)
    a.tick_params(axis="y", length=0)
    items.append(
        (
            "reference atlas",
            "viz/labels.tsv",
            "Concordance with harmonized source labels in strata with at least 1,000 interpretable labels. Source labels informed annotation, so this is an internal check. Colors follow B.",
        )
    )
    for j, (k, title) in enumerate(
        [("neighbour_vote", "Lineage vote"), ("subcluster_vote", "Subtype vote")]
    ):
        a = p.panel("HI"[j], (75 + 54 * j, 117, 54, 63), title, (12, 10, 5, 12))
        for te, c in [("cell", BLUE), ("nucleus", PURPLE)]:
            h = q[(q.measure == k) & (q.technology == te)]
            a.step(h.x, h.n.cumsum() * 100 / h.denom, where="post", color=c)
        a.set(
            xticks=[0, 0.5, 1] if j == 0 else [0.4, 0.7, 1],
            xlabel="Vote fraction",
            ylabel="Cumulative (%)",
            yticks=[0, 50, 100],
        )
        items.append(
            (
                "reference atlas",
                "viz/quality.tsv",
                "Cumulative distribution of the "
                + title.lower()
                + " in the named atlas. Colors follow B.",
            )
        )
    finish(p, items)


def s3():
    p = Page("S3", 246)
    t = orig("grid.tsv")
    for j, (metric, title, lab) in enumerate(
        [
            ("loss", "Donor holdout", "Residual energy"),
            ("stability", "Random starts", "Mean cosine"),
        ]
    ):
        a = p.panel("AB"[j], (61 * j, 0, 61, 61), title, (14, 11, 4, 12))
        for (pr, c, _, _), co in zip(focus, cols):
            b = t[(t.p == pr) & (t.cluster == c)]
            a.plot(b["rank"], b[metric], color=co, lw=1.35)
            s = b[b["rank"] == b.K]
            a.scatter(s.K, s[metric], s=17, c=co, zorder=4, edgecolor="white", lw=0.45)
        a.set_xticks([3, 6, 9, 12])
        a.set_xlabel("Factor rank")
        a.set_ylabel(lab)
        a.yaxis.set_major_locator(MaxNLocator(4))
    a = p.panel("C", (122, 0, 61, 61), "Resampled donors", (14, 11, 4, 12))
    u = orig("bootstrap.tsv")
    box(
        a,
        [u[u.signature == k].overlap for _, _, _, k in focus],
        list("TMEGA"),
        cols,
        "Genes retained",
    )
    for j, (metric, title, lab) in enumerate(
        [
            ("median", "Cell sampling", "Rank correlation"),
            ("bias", "Depth bias", "Score difference"),
        ]
    ):
        a = p.panel("DE"[j], (61 * j, 61, 61, 63), title, (15, 10, 4, 13))
        v = orig("../evaluation/downsample/summary.tsv")
        for i, (pr, c, _, k) in enumerate(focus[:3]):
            b = v[v.signature == k].sort_values("depth")
            a.plot(b.depth, b[metric], "-o", color=cols[i], ms=4)
            if j == 0:
                a.fill_between(b.depth, b.lo, b.hi, color=cols[i], alpha=0.12)
        a.set_xticks([20, 50, 100])
        a.set_xlabel("Cells per donor")
        a.set_ylabel(lab)
        a.yaxis.set_major_locator(MaxNLocator(4))
        if j == 1:
            line(a)
            legend(a, ["T", "M", "E"], cols[:3], "lower right", 3)
    a = p.panel("F", (122, 61, 61, 63), "Remove top genes", (15, 10, 5, 13))
    for i, (pr, c, _, k) in enumerate(focus):
        b = E[E.cluster == c].pivot(index=["p", "dx"], columns="signature", values="beta")
        a.scatter(b[k], b[k + "_trim"], s=16, c=cols[i], edgecolor="white", lw=0.4)
    a.plot([-1, 1.8], [-1, 1.8], lw=0.7, color="black", ls="--", zorder=-2)
    a.set(xticks=[-1, 0, 1], yticks=[-1, 0, 1], xlabel="Full effect (SD)", ylabel="Trimmed (SD)")
    a = p.panel("G", (0, 124, 61, 66), "Single gene vs set", (15, 10, 4, 13))
    for i, (pr, c, _, k) in enumerate(focus):
        b = E[E.cluster == c].pivot(index=["p", "dx"], columns="signature", values="beta")
        a.scatter(b[k], b[k + "_top"], s=17, c=cols[i], edgecolor="white", lw=0.4)
    a.plot([-1, 1.8], [-1, 1.8], lw=0.7, color="black", ls="--", zorder=-2)
    a.set(xticks=[-1, 0, 1], yticks=[-1, 0, 1], xlabel="Full effect (SD)", ylabel="Top gene (SD)")
    a = p.panel("H", (61, 124, 61, 66), "Earlier IFN scores", (16, 10, 4, 13))
    for i, (pr, c, _, k) in enumerate(focus[:2]):
        b = E[E.cluster == c].pivot(index=["p", "dx"], columns="signature", values="beta")
        a.scatter(b[k], b["MP_" + c + "_01"], s=18, c=cols[i], lw=0.25, edgecolor="white")
    a.plot([-1, 1.8], [-1, 1.8], lw=0.7, color="black", ls="--", zorder=-2)
    a.set(xticks=[-1, 0, 1], yticks=[-1, 0, 1], xlabel="New effect (SD)", ylabel="Prior genes (SD)")
    a = p.panel("I", (122, 124, 61, 66), "Other blood sources", (15, 10, 5, 15))
    b = orig("transfers.tsv")
    for i, (pr, c, _, k) in enumerate(focus[:2]):
        h = b[
            (b.p == pr)
            & b.signature.str.contains("_blood__")
            & ~b.signature.str.startswith(pr)
            & (b.cluster == c)
        ]
        q = h.assign(origin=h.signature.str.split("__").str[0])
        for j, key in enumerate(blood[1:]):
            y = q[q.origin == key].beta
            if len(y):
                a.scatter(
                    j + (0.13 if i else -0.13) + np.linspace(-0.045, 0.045, len(y)),
                    y,
                    s=12,
                    lw=0,
                    c=cols[i],
                )
    a.set_xticks(
        range(5),
        ["RA 1", "RA 2", "JDM", "Sepsis", "Liver"],
        rotation=47,
        ha="right",
        rotation_mode="anchor",
    )
    a.set_ylabel("SLE effect (SD)")
    line(a)
    a.set_xlim(-0.48, 4.52)
    legend(a, ["T", "M"], cols[:2], "upper right", 2, bbox_to_anchor=(1, 1.16))
    finish(
        p,
        [
            (
                "Consensus NMF",
                "grid.tsv",
                "Reconstruction loss as a fraction of squared signal in a 20% donor holdout. Lines and colors follow the five programs in C, with dots at the selected rank. Selection uses these donors, so the errors describe tuning.",
            ),
            (
                "Consensus NMF",
                "grid.tsv",
                "Mean cosine to a matched consensus over 30 random starts at each rank, with the same split as A.",
            ),
            (
                "Consensus NMF",
                "bootstrap.tsv",
                "Best overlap among 30 leading genes after repeating feature selection and fitting four starts at the fixed rank in each of 30 donor bootstraps. T and M indicate IFN programs, E ileal DUOX, G microglial CCL3, A astrocyte SOCS3. These colors also apply to A, B, F and G.",
            ),
            (
                "Count matrices",
                "../evaluation/downsample/summary.tsv",
                "Median Spearman correlation with the full donor score over ten draws. Shading spans the observed range. Each draw used nested samples of 20, 50 or 100 cells per donor in T cells (261 donors), monocytes and macrophages (259), and epithelium (248).",
            ),
            (
                "Count matrices",
                "../evaluation/downsample/summary.tsv",
                "Mean resampled minus full score. The rank correlation in D does not imply absolute agreement.",
            ),
            (
                "Effects",
                "effects.tsv",
                "Standardized case differences with all 30 genes and after removing the five highest weights from each program. Each point represents a lineage and study comparison.",
            ),
            (
                "Effects",
                "effects.tsv",
                "The same contrast estimated with the full score or the leading single gene. Dashed lines in F–H mark equality.",
            ),
            (
                "Prior signatures",
                "effects.tsv",
                "Previous MP_T_01 and MP_MonoMac_01 lists rescored on the frozen donor aggregates. Points use the same studies and models as the newly learned IFN factors.",
            ),
            (
                "Transfers",
                "transfers.tsv",
                "Each dot is a factor trained in another blood source and scored in SLE blood in the same lineage. This includes all measurable factors, including weak ones. Liver refers to the blood dataset for metabolic liver disease.",
            ),
        ],
    )


def s4():
    p = Page("S4", 247)
    a = p.panel("A", (0, 0, 61, 66), "Minimum cell count", (14, 11, 5, 13))
    for j, (pr, c, ix, k) in enumerate(focus):
        h = SX[SX.p.eq(pr) & SX.cluster.eq(c) & (SX.umi <= 10000)]
        if j >= 3:
            h = h[h.dx == "04.03"]
        a.plot(h.dn, h.beta, "-o", c=cols[j])
    a.set(
        xticks=[10, 20, 50, 100],
        xticklabels=["10", "20", "50", "100"],
        xlim=[5, 106],
        ylim=[-0.48, 2.15],
        xlabel="Cells per donor",
        ylabel="Difference (SD)",
    )
    line(a)
    a.set_xticks([10, 50, 100])
    legend(a, list("TMEGA"), cols, "upper center", 3)
    a = p.panel("B", (61, 0, 61, 66), "Minimum counts", (15, 11, 4, 13))
    u = SX[SX.dn.eq(20)].pivot(index=["p", "cluster", "dx"], columns="umi", values="beta").dropna()
    a.scatter(u[10000], u[25000], s=8, c=BLUE, lw=0, alpha=0.6)
    a.plot([-1.7, 2.1], [-1.7, 2.1], "--", color="black", lw=0.65)
    a.set(
        xlabel="10k counts (SD)",
        ylabel="25k counts (SD)",
        xticks=[-1, 0, 1, 2],
        yticks=[-1, 0, 1, 2],
    )
    a = p.panel("C", (122, 0, 61, 66), "SLE share estimates", (17, 11, 5, 13))
    v = (
        A[A.p.eq(blood[0])]
        .pivot(index="cluster", columns="denominator", values="beta")
        .reindex(["T.02", "T.07", "MonoMac.01", "MonoMac.05", "MonoMac.07"])
    )
    for j, k in enumerate(["parent", "all", "RNA"]):
        a.scatter(
            v[["prop", "allprop", "rna"][j]],
            np.arange(len(v)) + 0.21 * j,
            c=[PURPLE, BLUE, RED][j],
            s=15,
        )
    a.axvline(0, 0, 0.757, lw=0.65, c="black", ls=(0, (3, 2)), zorder=-5)
    a.set_yticks(np.arange(5) + 0.21, ["T.02", "T.07", "M.01", "M.05", "M.07"])
    a.set(ylim=(5, -1.8), xticks=[-20, 0, 20], xlabel="Change (pp)")
    simpl(a, ("left",))
    legend(a, ["Parent", "All", "RNA"], [PURPLE, BLUE, RED], "upper center", 2)
    a = p.panel("D", (0, 66, 61, 68), "SLE donor models", (15, 10, 4, 13))
    m = orig("models/218acb_blood__01.02__MonoMac.de.tsv.gz")
    t = orig("models/218acb_blood__01.02__T.de.tsv.gz")
    e = m.merge(t, on="gene", suffixes=["_M", "_T"])
    e["Both"] = (e["adj.P.Val_M"] < 0.05) & (e["adj.P.Val_T"] < 0.05)
    e["ifn"] = e.gene.isin(sets["shared"].split("|"))
    write(e[["gene", "logFC_T", "logFC_M", "Both", "ifn"]], "viz/voom.tsv")
    for j, sel in enumerate([~e.Both, e.Both, e["ifn"]]):
        h = e[sel]
        a.scatter(
            h.logFC_T,
            h.logFC_M,
            c=[PAL[15], BLUE, RED][j],
            s=[3, 4, 10][j],
            alpha=[0.42, 0.74, 1][j],
            lw=0,
        )
    a.set_xlabel("T cells (log2 FC)")
    a.set_ylabel("Myeloid (log2 FC)")
    line(a, True)
    line(a)
    legend(a, ["Joint", "IFN"], [BLUE, RED], "upper left")
    a = p.panel("E", (61, 66, 61, 68), "Cortical age limits", (17, 10, 5, 13))
    h = orig("cortex.tsv")
    h = h[h.cluster == "Microglia"].sort_values(["dx", "age"])
    fit(
        a,
        ["AD all", "≥ 70", "≥ 80", "PD all", "≥ 70", "≥ 80"],
        values(h),
        [TEAL] * 3 + [PURPLE] * 3,
        "CCL3 score (SD)",
    )
    a = p.panel("F", (122, 66, 61, 68), "Blood mixtures", (19, 11, 5, 13))
    m = orig("../evaluation/mixture/by_p_lineage.tsv")
    u = orig("../evaluation/mixture/by_lineage.tsv")
    for j, k in enumerate(["B", "NK", "MonoMac", "T"]):
        s = m[m.lineage == k].mae
        a.scatter(s * 100, j + np.linspace(-0.17, 0.17, len(s)), color=LINE[k], s=14, lw=0)
        a.plot(u[u.lineage == k].mae * 100, [j], marker="|", ms=12, c="black", mew=1.4)
    a.set(ylim=(3.5, -0.5), xlabel="Absolute error (pp)")
    a.set_yticks(range(4), ["B", "NK", "M", "T"])
    simpl(a, ("left",))
    a.xaxis.set_major_locator(MaxNLocator(4))
    a = p.panel("G", (0, 134, 61, 68), "Cross-lineage signal", (15, 10, 5, 13))
    v = orig("coupling.tsv")
    v = v.pivot(index=["p", "dx"], columns="type", values="r")
    c = [BLUE if p.endswith("blood") else TEAL for p, dx in v.index]
    a.scatter(v.top30, v.disjoint, s=21, c=c, lw=0.3, edgecolor="white")
    a.plot([-0.2, 1], [-0.2, 1], "--", color="black", lw=0.65)
    a.set(
        xlabel="All genes (r)",
        ylabel="Disjoint genes (r)",
        xticks=[0, 0.5, 1],
        yticks=[0, 0.5, 1],
        ylim=(-0.32, 1.07),
    )
    legend(a, ["Blood", "Tissue"], [BLUE, TEAL], "upper left")
    a = p.panel("H", (61, 134, 61, 68), "Bulk validation sets", (15, 11, 4, 16))
    r = orig("../evaluation/bulk/sensitivity.tsv")
    v = (
        r.assign(eligible=r.n >= 2, support=r.q_two < 0.05)
        .groupby("scenario")[["eligible", "support"]]
        .sum()
        .loc[["any", "all_healthy", "cross"]]
    )
    a.bar(range(3), v.eligible, width=0.63, color=PAL[1])
    a.bar(range(3), v.support, width=0.63, color=PURPLE)
    for i, (ne, ns) in enumerate(v.values):
        a.text(i, ne + 4, str(ne), ha="center")
        a.text(i, ns + 4, str(ns), ha="center")
    a.set_ylim(0, 244)
    a.set_ylabel("Bulk modules")
    a.set_xticks(
        range(3), ["All", "Healthy", "Cross"], rotation=25, ha="right", rotation_mode="anchor"
    )
    legend(a, ["Eligible", "Passed"], [PAL[1], PURPLE], "upper right")
    a = p.panel("I", (122, 134, 61, 68), "Skin OAS2 module", (22, 10, 4, 13))
    v = orig("../evaluation/bulk/effects.tsv")
    t = v[(v.module == "0601_Skin_11") & v.split.ne("discovery")].copy()
    t = t.sort_values(["assay", "effect"]).reset_index(drop=True)
    for j, v in t.iterrows():
        c = RED if v.assay == "counts" else BLUE
        a.plot([v.lo, v.hi], [j, j], lw=1, c=c)
        a.plot(v.effect, j, "o", ms=3.1, c=c)
    a.set_yticks([4.5, 11.5], ["Array", "RNA-seq"])
    a.set_ylim(13.6, -0.6)
    a.set_xlabel("Effect (SD)")
    line(a, True)
    simpl(a, ("left",))
    a.xaxis.set_major_locator(MaxNLocator(3))
    finish(
        p,
        [
            (
                "Sensitivity",
                "sensitivity.tsv",
                "Program effects across four minimum cell counts in the five discovery strata of Fig. 2B. At ten profiles the minimum library size was 5,000 counts. At higher thresholds it was 10,000. T and M use SLE, E uses CD, G and A use Alzheimer disease.",
            ),
            (
                "Sensitivity",
                "sensitivity.tsv",
                "Contrasts estimable under both count thresholds with at least 20 profiles per donor. Programs are matched to their respective lineages. The diagonal denotes equality.",
            ),
            (
                "SLE blood",
                "abundance.tsv",
                "Case differences in subtype contributions to the parent cell count, the full named cell count and the RNA share of the parent, using the same donor eligibility within each subtype.",
            ),
            (
                "SLE blood",
                "viz/voom.tsv",
                "TMM and limma-voom log2 fold changes for genes tested in both T and monocyte/macrophage models. Joint indicates BH q below 0.05 within both gene tests. Red marks tested genes shared by the two IFN programs regardless of significance.",
            ),
            (
                "Cortical nuclei",
                "cortex.tsv",
                "Joint AD and PD model of the CCL3 microglial program after restricting to older donors. Age and sex remain covariates. Intervals are 95% HC3 estimates.",
            ),
            (
                "Atlas mixtures",
                "../evaluation/mixture/by_p_lineage.tsv",
                "Absolute error in recovered cell shares using a nonnegative reference estimated without the test source. Dots represent seven sources, ticks the pooled mean across 437 donors. The denominator is the four measured lineages.",
            ),
            (
                "Cross-lineage scores",
                "coupling.tsv",
                "Within-study partial correlations before and after removal of 15 shared genes. Each dot represents one comparison. Tissues and blood are distinguished by color.",
            ),
            (
                "Bulk models",
                "../evaluation/bulk/sensitivity.tsv",
                "Numbers of modules with at least two evaluable sources and with directional replication at BH q below 0.05. Healthy requires explicit healthy references and five units per arm for training and testing. Cross requires a different test platform.",
            ),
            (
                "Psoriasis",
                "../evaluation/bulk/effects.tsv",
                "Each held-out study of the OAS2-led psoriasis module is shown with its 95% interval. The training study is excluded. Array and RNA sequencing results use the same weights.",
            ),
        ],
    )


if __name__ == "__main__":
    for arg in sys.argv[1:]:
        globals()[arg]()
