from art import *


def plot():
    f = Sheet("S3")
    p = f.panel
    m = read("membership.tsv")
    lead = read("families.tsv").set_index("family").lead.to_dict()
    fam = ["PF001", "PF004", "PF006", "PF011", "PF014", "PF016", "PF030", "PF017", "PF019", "PF028"]
    m = m[m.family.isin(fam)]
    z = m.groupby(["family", "lineage"]).block.nunique().reset_index()
    extract("sources", z)
    ls = [
        "T",
        "NK",
        "B",
        "Plasma",
        "DC",
        "MonoMac",
        "Endothelial",
        "Fibroblast",
        "Epithelial",
        "Astrocyte",
        "Microglia",
    ]
    h = (
        z.pivot(index="family", columns="lineage", values="block")
        .reindex(index=fam, columns=ls)
        .rename(index=lead, columns=cl)
    )
    f.heat(
        (0, 0, 74, 65),
        "Local programs by lineage",
        "sources",
        "Independent source groups yielding a consensus NMF factor assigned to a family within a lineage. White means no such factor. Names indicate the leading family gene. M, Fib, Endo, Epi, MG and Astro indicate myeloid cells, fibroblasts, endothelium, epithelium, microglia and astrocytes.",
        h,
        (0, 25),
        [0, 10, 20, 25],
        (18, 9, 10, 14),
        rot=60,
        mp=teal,
    )
    bind = m[["family", "lineage", "members", "block", "cluster", "id"]].copy()
    bind["gene"] = bind.members.str.split("|")
    bind = bind.explode("gene")
    b = bind.groupby(["family", "gene", "lineage"]).block.nunique().reset_index()
    extract("loading_sources", b)
    for ii, (k, name, ls, extent) in enumerate(
        [
            ("PF004", "Interferon genes", ["T", "B", "NK", "MonoMac", "DC", "Epithelial"], 13),
            ("PF016", "Myeloid genes", ["MonoMac", "T", "DC"], 12),
        ]
    ):
        b0 = b[b.family == k].pivot(index="gene", columns="lineage", values="block").fillna(0)
        row = read("families.tsv").set_index("family").loc[k, "genes"].split("|")[:10]
        hh = b0.reindex(index=row, columns=ls).rename(columns=cl)
        f.heat(
            [(74, 0, 59, 65), (133, 0, 50, 65)][ii],
            name,
            "loading_sources",
            "Number of sources contributing "
            + k
            + " factors that contain each gene among the top 30 loadings by lineage. Displayed genes are the ten leading family members after voting across sources. A source contributes once per gene and lineage.",
            hh,
            (0, extent),
            [0, 6, extent],
            (19, 9, 10, 14),
            rot=45 if not ii else 0,
            mp=teal,
        )
    r = read("refit.tsv")
    rs = r.groupby(["family", "split"]).jaccard.median().reset_index()
    extract("refit_summary", rs)
    a = p(
        (0, 65, 51, 60),
        "Refitted families",
        "refit_summary",
        "Median Jaccard similarities between original and best-matching family after refitting the graph, over 40 source (blue) and 29 disease (red) exclusions. Seven candidate families are labeled. Models share the original local factors.",
        (16, 14, 3, 12),
    )
    q = rs.pivot(index="family", columns="split", values="jaccard").reindex(fam[:7])
    y = np.arange(len(q))
    a.hlines(y, q.block, q.dx, color="#7c878a", lw=0.8)
    a.scatter(q.block, y - 0.08, c=BLUE, s=13, lw=0.3, ec="white")
    a.scatter(q.dx, y + 0.08, c=RED, s=13, lw=0.3, ec="white")
    a.set(
        yticks=y,
        yticklabels=[lead[k] for k in q.index],
        ylim=(len(q) - 0.44, -0.56),
        xlim=(0.49, 1.04),
        xticks=[0.5, 0.75, 1],
        xticklabels=["0.5", "0.75", "1"],
        xlabel="Jaccard",
    )
    a.tick_params(axis="y", length=0)
    key(a, ["Study", "Dx"], x=0.02, y=1.11, delta=0.57)
    labels = ["T_IFN", "M_IFN", "E_DUOX", "G_CCL3", "A_SOCS"]
    z = extract("bootstrap", read("bootstrap.tsv", here9))
    a = p(
        (51, 65, 44, 60),
        "Program cores",
        "bootstrap",
        "Number of overlapping top 30 genes in 30 donor resamples per program. T and M denote IFN in lupus T cells and myeloid cells, E denotes ileal epithelial DUOX, G denotes microglial CCL3 and A denotes astrocyte SOCS3.",
        (10, 9, 3, 9),
    )
    dots(
        a,
        [z[z.signature == k].overlap for k in labels],
        "Shared genes",
        ["T", "M", "E", "G", "A"],
        [BLUE, TEAL, RED, PURPLE, GOLD],
    )
    s = extract("spectra_corr", read("spectra.tsv"))
    a = p(
        (95, 65, 45, 60),
        "IFN programs",
        "spectra_corr",
        "Agreement between donor IFN scores and matched Spectra factor activity in T and myeloid cells. Paired lines join the two lineages from SLE, juvenile dermatomyositis (JDM) and sepsis.",
        (14, 13, 4, 9),
    )
    s1 = s[
        (
            (s.lineage == "T") & (s.label == "T_IFN")
            | (s.lineage == "MonoMac") & (s.label == "M_IFN")
        )
        & s.p.str.endswith("blood")
    ]
    teststrip(a, s1.pval.max(), "Max P")
    for j, q in enumerate([S, L, "a199ca_blood"]):
        h = s1[s1.p == q].set_index("lineage").loc[["T", "MonoMac"]]
        a.plot([0, 0.79], h.rho, "o-", color=cols[j])
        a.text(0.90, h.rho.iloc[1] + [0.005, 0, -0.005][j], nick(q), va="center")
    a.set(
        xticks=[0, 0.79],
        xticklabels=["T", "M"],
        ylim=(0.7, 0.96),
        yticks=[0.7, 0.8, 0.9],
        xlim=(-0.2, 2),
        ylabel="Spectra ρ",
    )
    v = extract(
        "spectra_obs", read("spectra_scores.tsv").query('label in ["T_IFN","M_IFN","E_DUOX"]')
    )
    a = p(
        (140, 65, 43, 60),
        "CD DUOX",
        "spectra_obs",
        "Rank relationship of Spectra and the DUOX score in ileal epithelium. Each point represents a donor. Factor matching used gene overlap with the reference program. The two methods use the same specimens.",
        (13, 13, 3, 12),
    )

    def scat(a, q, c, l):
        t = v[(v.p == q) & (v.lineage == c) & (v.label == l)]
        rho = st.spearmanr(t.score, t.spectra).statistic
        scatter(
            a,
            t.score.rank(),
            t.spectra.rank(),
            np.zeros(len(t)),
            "Score rank",
            "Spectra rank",
            size=6,
        )
        teststrip(a, st.spearmanr(t.score, t.spectra).pvalue, extra="ρ = %.2f" % rho)

    scat(a, C, "Epithelial", "E_DUOX")
    # Compare disjoint signatures after re-voting without each test source and diagnosis.
    v = df("network_votes").query("stable").copy()
    assert len(v) == 26
    v["core"] = v.edge.str.count("PF004").eq(2) & ~v.edge.str.contains("Plasma|Epithelial")
    v["within"] = [k.split("__")[0][-5:] == k[-5:] for k in v.edge]
    for i, (group, title, mask) in enumerate(
        [
            ("core", "IFN core", v.core),
            ("shared", "Shared programs", ~v.core & v.within),
            ("mixed", "Distinct programs", ~v.within),
        ]
    ):
        w = v[mask].sort_values("median_base", ascending=False)
        a = p(
            [(0, 125, 54, 58), (54, 125, 67, 58), (121, 125, 62, 58)][i],
            title,
            "network_votes",
            "Median donor partial correlations across eligible source groups. Points represent original signatures (All) and gene voting after excluding test sources (Src) or test diagnoses (Dx) from fixed NMF families. Max q is the largest BH value across the three screens. The panels show all 26 links with consistent direction and q < 0.05 throughout. Numbers are PF family identifiers. Ast and MG indicate astrocytes and microglia. EC and Mu indicate endothelial and mural cells.",
            ([12, 24, 22][i], 14, 2, 11),
        )
        labs = []

        def node(k, code):
            line, fam = k.split("_")
            return {
                **cl,
                "Astrocyte": "Ast",
                "Endothelial": "EC",
                "Mural": "Mu",
                "Plasma": "PC",
            }.get(line, line) + (" " + fam[-2:] if code else "")

        for k in w.edge:
            l, r = k.split("__")
            labs.append((l[-2:] + "  " if i == 1 else "") + node(l, i == 2) + "–" + node(r, i == 2))
        y = np.arange(len(w))
        reserve(a, 11.5)
        for j, k in enumerate(["base", "src", "dx"]):
            a.scatter(
                w["median_" + k],
                y + (j - 1) * 0.19,
                s=8,
                c=[PURPLE, BLUE, RED][j],
                lw=0.2,
                ec="white",
            )
        a.set(
            yticks=y,
            yticklabels=labs,
            ylim=(len(w) - 0.47, -0.56),
            xlabel="Median r",
            xlim=(0.55, 0.99) if i == 0 else (0.10, 0.78),
        )
        a.tick_params(axis="y", length=0)
        ticks(a, 3, None)
        statvec(a, w.max_q, y, "Max q", offset=11.8)
        key(
            a,
            ["All", "Src", "Dx"],
            [PURPLE, BLUE, RED],
            x=-[0.17, 0.32, 0.42][i],
            y=1.125,
            delta=0.38,
        )
    m = extract("ifn_refit", read("refit_test.tsv"))
    a = p(
        (0, 183, 51, 64),
        "Lupus IFN",
        "ifn_refit",
        "Rebuilding the graph without lupus-associated sources gave elevated IFN in T and myeloid cells, GZMK+ CD8 T cells, VCAN+ and CDKN1C+ monocytes. Effects account for depth and cell count, with HC3 95% intervals.",
        (15, 13, 4, 12),
    )
    row = m[m.p == S].set_index("cluster").loc[["T", "T.05", "MonoMac", "MonoMac.01", "MonoMac.06"]]

    def view(q):
        return q[["adj", "low", "high", "q_adj"]].rename(
            columns=dict(adj="beta", low="lo", high="hi", q_adj="q")
        )

    forest(
        a, view(row), ["T", "GZMK", "M", "VCAN", "CDKN1C"], cs=[PURPLE, PURPLE, BLUE, BLUE, BLUE]
    )
    a = p(
        (51, 183, 50, 64),
        "CD IFN",
        "ifn_refit",
        "Crohn ileal effects after excluding all CD-associated sources from the family graph. LEF1 marks the T.06 subtype. CD 1 and CD 2 share a source. Bars give HC3 95% intervals.",
        (10, 14, 4, 12),
    )
    r = m[
        (m.p.isin([C, D]))
        & (m.group == "all")
        & (m.cluster.isin(["T", "T.06", "Epithelial", "MonoMac"]))
    ].copy()
    u = view(r)
    u["cat"] = r.cluster.map({**cl, "T.06": "LEF1"})
    u["group"] = r.p.map(nick)
    pair(a, u, ["CD 1", "CD 2"], ["T", "LEF1", "M", "Epi"])
    key(a, ["CD 1", "CD 2"], x=0.03, delta=0.5)
    for j, k in enumerate([C, D]):
        a = p(
            (101 + 41 * j, 183, 41, 64),
            nick(k) + " LEF1+",
            "ifn_refit",
            "IFN in LEF1+ T cells. All CD, uninflamed (U) and inflamed (I) tissue versus references followed by the within-disease I versus U contrast. Separate donors contribute to I and U. The two CD datasets share a source. Intervals are HC3 95%.",
            (11, 13, 4, 12),
        )
        r = (
            m[(m.p == k) & (m.cluster == "T.06")]
            .set_index("group")
            .loc[["all", "uninflamed", "inflamed", "local"]]
        )
        forest(a, view(r), ["All", "U", "I", "I vs U"], cs=[PURPLE, TEAL, RED, BLUE])
    f.save()


if __name__ == "__main__":
    plot()
