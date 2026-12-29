from front import *


def s1():
    p = Page("S1", 206)
    a = p.panel("A", (0, 0, 91, 50), "RNA atlas project selection", (32, 9, 2, 3))
    status = sc.status.value_counts()
    hbar(
        a,
        ["Included", "Technical hold", "Duplicate", "Secondary", "Context", "Out of scope"],
        [
            status.included,
            status.iloc[
                [
                    i
                    for i, k in enumerate(status.index)
                    if k
                    in [
                        "container_unresolved",
                        "droplet_calling_required",
                        "matrix_unresolved",
                        "scale_unresolved",
                    ]
                ]
            ].sum(),
            26,
            23,
            15,
            14,
        ],
        colors=[TEAL] + [PAL[8]] * 5,
    )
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
    n = read("sources.tsv").n.astype(int).sum()
    vals = st.profiles.iloc[:4].tolist() + [
        n,
        read("specimens.tsv").n.astype(int).sum(),
        read("viz/used.tsv").n.astype(int).sum(),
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
    details(
        p,
        [
            (
                "Registry",
                "../../cohort_design/blueprint/audit/sc.tsv",
                "Disposition of 379 scRNA and snRNA registry projects. The technical category combines container, matrix, scale and droplet review.",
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
    p = Page("S2", 238)
    q = df("viz/quality.tsv")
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
    v = df("viz/mito.tsv")
    pc = (100 * v.mt / v.counts).values
    a.bar(range(2), pc, color=[BLUE, PURPLE], width=0.57)
    a.set_xticks(range(2), ["Cells", "Nuclei"])
    a.set_ylim(0, 120)
    a.set_yticks([0, 50, 100])
    a.set_ylabel("Count profiles (%)")
    for j, n in enumerate(pc):
        a.text(j, n + 3, f"{n:.1f}%", ha="center")
    a = p.panel("E", (61, 57, 61, 60), "GSE118257 review", (13, 10, 4, 12))
    mt = df("viz/mito_review.tsv.gz")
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
    v = df("viz/tech.tsv")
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
    v = df("viz/labels.tsv")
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
    mix = df("../clinical/derived/mixing.tsv")
    for j, (k, title) in enumerate(
        [("source", "Neighbors from the same source"), ("lineage", "Neighbors of the same lineage")]
    ):
        a = p.panel("JK"[j], (j * 91.5, 180, 91.5, 58), title, (14, 11, 5, 12))
        for te, c in [("cell", BLUE), ("nucleus", PURPLE)]:
            h = mix[mix.modality == te]
            for r in h.itertuples():
                a.plot(
                    [0, 1],
                    np.array([getattr(r, k + "_before"), getattr(r, k + "_after")]) * 100,
                    "-o",
                    lw=0.7,
                    ms=2.6,
                    c=c,
                    alpha=0.8,
                )
        a.set(
            xticks=[0, 1],
            xticklabels=["Before", "Integrated"],
            xlim=(-0.28, 1.75),
            ylabel="Neighbors (%)",
        )
        legend(a, ["Cells", "Nuclei"], [BLUE, PURPLE], "center right")
        items.append(
            (
                "atlas reference",
                "../clinical/derived/mixing.tsv",
                "Fraction of 15 nearest cosine neighbors with the same "
                + k
                + " before and after integration. Each line represents a tissue and technology stratum. We balanced source groups within strata, retaining 35,878 reference profiles. The correction used lineage labels. This is an internal diagnostic.",
            )
        )
    details(p, items)


if __name__ == "__main__":
    s1()
    s2()
