from tx import *


def link(p, r, a, b):
    z = grab("coupling_adjusted").query("left==@a and right==@b").iloc[0]
    d = grab("coupling_points").query("left==@a and right==@b")
    ax = add(
        p,
        r,
        names[a] + " family",
        "coupling_points",
        f"Disjoint change scores for {names[a]} and {names[b]} families. We removed shared genes and kept only genes measured in all three studies. Coordinates are standardized within-study change ranks after removing both baseline ranks within each study. Each point is one person. The common outcome PF048 is the entire lymphatic-enriched family. Pooled HC3 β = {z.beta:.3f} with study indicators, 95% CI {z.lo:.3f} to {z.hi:.3f}. BH q = {z.q:.2g} over 91 pairs. Teal, coral and purple denote Ixe, Sec and Bro."
        + paired,
        (11.5, 8, 3, 11),
    )
    for j, k in enumerate([178228, 201827, 268958]):
        m = d[d.geo == k]
        ax.scatter(m.x, m.y, c=armcols[j], ec="white", s=10, lw=0.24)
    line(ax, d.x, d.y, ci=False)
    ax.set(xlabel="Δ " + a, ylabel="Δ " + b, ylim=(-2.1, 3.13))
    ax.set_xticks([-1.5, 0, 1.5])
    ax.set_yticks([-1.5, 0, 1.5])
    mark(ax, "β " + f2(z.beta) + "  " + pnum(z.q, "q"), (0.5, 0.98), align="center")


def drugtime(p, bb, drug):
    ax = add(
        p,
        bb,
        drug,
        "cross_test",
        "Changes in lesion ranks for the 13 nonlesional hits (13), the remaining 17 SK1 genes (17) and the myeloid IFN set from baseline. Points are observed visit means with paired t intervals. Ixe weeks 1, 2 and 4 used 27, 24 and 27 pairs. Bro weeks 4 and 12 used 35 and 33 pairs. No longitudinal nonlesional tissue is available in these two studies.",
        (13, 8, 2.7, 10.7),
    )
    hzero(ax)
    for j, k in enumerate(["NL13", "SK17", "M_IFN"]):
        d = rd("cross_test")
        z = d.loc[d.series.str.contains(drug) & d.score.eq(k) & d.contrast.eq("dL")].copy()
        z["week"] = z.series.str.split("_").str[-1].astype(int) // 7
        z = z.sort_values("week")
        x = np.arange(len(z)) + (j - 1) * 0.13
        c = [RED, TEAL, PURPLE][j]
        ax.plot(x, z["mean"], c=c, lw=0.84)
        for x0, h in zip(x, z.itertuples()):
            interval(ax, x0, [h.mean, h.lo, h.hi], c, False, sz=4.2)
            dotq(ax, h.q)
    ax.set(xlim=(-0.35, len(x) - 0.65), ylim=(-62, 19), xlabel="Week", ylabel="Δ lesion rank")
    ax.set_xticks(range(len(x)), z.week)
    key(ax, ["13", "17", "IFN"], [RED, TEAL, PURPLE], loc="upper center", n=3)
    ax.set_xlabel("Week   ● q<0.05")
    p.legs[-1][-1] += " Filled dots denote q < 0.05 after BH correction."


def S10():
    p = Page("S10", height=247)
    r = panelrow(0, 55, [76, 55, 52])
    a = add(
        p,
        r[0],
        "Tissue responses, q<0.004",
        "tissue_models",
        "Each heatmap column gives a separate tissue source, grouped by diagnosis. The top eight unique lead genes by sign test q and P are displayed. One paired active contrast per source and program was selected by sample size and visit. Rows represent archived gene sets scored in bulk tissue. Values are mean change in ranks, with a scale of ±18. White gaps are missing scores or near zero. As, asthma. Ps, psoriasis. AD, atopic dermatitis.",
        (18, 8, 11, 9),
    )
    z = grab("tissue_models")
    dxmap = {1.01: "RA", 1.05: "SSc", 2.01: "CD", 2.02: "UC", 3.01: "As", 6.01: "Ps", 6.02: "AD"}
    order = (
        z[["block", "disease_id"]]
        .drop_duplicates()
        .sort_values(["disease_id", "block"])
        .reset_index(drop=True)
    )
    sel0 = grab("direction").sort_values(["q", "p"]).drop_duplicates("lead").head(8)
    mat = z.pivot(index="program", columns="block", values="effect").reindex(
        index=sel0.program, columns=order.block
    )
    hm(p, a, mat, [""] * len(order), sel0.lead, [-18, 18], quiet=True)
    pos = []
    ticks = []
    for dx, rows in order.groupby("disease_id"):
        pos.append(np.mean(rows.index))
        ticks.append(dxmap[dx])
        a.axvline(rows.index.max() + 0.5, c="white", lw=1)
    a.set_xticks(pos, ticks, rotation=82, ha="right", rotation_mode="anchor")
    a = add(
        p,
        r[1],
        "Source means",
        "tissue_treatment",
        "Unweighted source means and 95% t intervals for the tissue programs shown in A. These longitudinal associations span heterogeneous drugs, timing and indications. The source programs do not imply that a particular cell lineage was measured directly.",
        (18, 8, 3, 11),
    )
    pin(a, sel0.lead)
    vzero(a)
    easy = grab("tissue_treatment").set_index("program")
    for i, k in enumerate(sel0.program):
        interval(a, i, easy.loc[k, ["mean", "lo", "hi"]], BLUE)
    a.set(xlabel="Δ tissue rank")
    for pt, qv in zip(a.lines[1:], easy.loc[sel0.program, "q"]):
        if qv >= 0.05:
            pt.set_markeredgecolor(BLUE)
            pt.set_markerfacecolor("white")
    topnote(a, "Filled q<0.05", 0.15)
    p.legs[-1][-1] += " Filled dots identify BH q < 0.05."
    a = add(
        p,
        r[2],
        "CCL20 program",
        "tissue_models",
        "Each dot is a distinct source. The CCL20 gene set (MP_MonoMac_03) decreased in 16 studies spanning seven diagnosis codes. Mean change −5.05 rank points. The two-sided sign test across sources had BH q = 0.0015. Group means are not estimates of individual drug efficacy.",
        (11, 8, 3, 11),
    )
    vzero(a)
    pin(a, list(dxmap.values()))
    for i, (dx, lbl) in enumerate(dxmap.items()):
        g = z.query("program=='MP_MonoMac_03' and disease_id==@dx").sort_values("effect")
        yy = np.linspace(-0.28, 0.28, len(g)) if len(g) > 1 else [0]
        a.scatter(
            g.effect, np.array(yy) + i, c=PAL[[0, 2, 4, 6, 7, 12, 13][i]], s=16, ec="black", lw=0.3
        )
    a.set(xlabel="Δ tissue rank", xlim=(-13, 1))
    a.set_xticks([-12, -8, -4, 0])
    topnote(a, "q=0.0015", 0.14)
    r = panelrow(55, 47, [47, 45, 46, 45])
    for box0, k in zip(
        r, [("PF026", "PF048"), ("PF016", "PF048"), ("PF014", "PF048"), ("PF006", "PF048")]
    ):
        link(p, box0, *k)
    r = panelrow(102, 51, [60, 61, 62])
    a = add(
        p,
        r[0],
        "Paired gene changes",
        "skin_genes",
        "Gene-level treatment contrasts at week 12 in GSE201827. The 15,537 points compare lesion and nonlesional expression on the submitted scale, using change on secukinumab minus change on placebo. Purple denotes SK1 and red denotes significant nonlesional genes. All 13 significant decreases in nonlesional skin are in SK1. FLRT1 increased.",
        (12, 8, 3, 11),
    )
    u = rd("skin_genes")
    a.scatter(u.L12, u.N12, color=PAL[15], s=3, lw=0, alpha=0.52, rasterized=True)
    hzero(a)
    vzero(a)
    for mask, c in [(u.SK1, PURPLE), (u.Nq < 0.05, RED)]:
        q = u[mask]
        a.scatter(q.L12, q.N12, color=c, ec="white", lw=0.3, s=14)
    a.set(xlim=(-7, 3.2), ylim=(-4.2, 1.75), xlabel="Lesion Δ intensity", ylabel="NL Δ intensity")
    key(a, ["SK1", "NL q<0.05"], [PURPLE, RED], loc="upper left", n=2)
    for g, dx, dy in [("SERPINB4", 0.14, -0.19), ("PI3", 0.2, -0.47), ("TCN1", -0.93, 0.18)]:
        h = u[u.gene == g].iloc[0]
        a.text(h.L12 + dx, h.N12 + dy, g)
    a = add(
        p,
        r[1],
        "Members, q<0.05",
        "opposed",
        "Gene rank changes in three studies for the top eight family members whose mean changes diverged from the remainder of a reversing family. Contrast tests compare each gene to its remaining members on a paired basis, then apply the maximum P value over three studies and BH correction over 288 member tests. Columns I, S and B identify Ixe, Sec and Bro. The three left columns are single genes. The three on the right give their remaining family means. Ranks shown on a scale of ±22. A significant contrast does not imply a significant single gene change.",
        (18, 8, 11, 11),
    )
    q = grab("opposed").query("program in @ordr and q<.05").nsmallest(8, "q")
    hm(
        p,
        a,
        q[[j + "_" + s for j in ["single", "other"] for s in ["178228", "201827", "268958"]]],
        ["I", "S", "B"] * 2,
        q.gene,
        [-22, 22],
    )
    a.axvline(2.5, c="black", lw=1.2)
    a.set_xlabel("Gene     Other")
    a = add(
        p,
        r[2],
        "Shared genes, q<0.05",
        "matched_genes",
        "Recomputing the five-direction reversal test using the identical measured gene intersection across the three projects retained the same eight families. Values are rank differences relative to baseline on each therapy. Labels give the atlas family lead gene.",
        (18, 8, 11, 8),
    )
    q = grab("matched_genes").set_index("program").loc[ordr]
    hm(p, a, q[["ixe", "sec", "bro"]], studies, keys(ordr), [-24, 24])
    r = panelrow(153, 46, [50, 50, 42, 41])
    for j, drug in enumerate(["Ixekizumab", "Brodalumab"]):
        drugtime(p, r[j], drug)
    for j, (g, lab0) in enumerate([("Sec12", "Week 12"), ("Sec52", "Week 52")]):
        a = add(
            p,
            r[j + 2],
            lab0 + " SK1",
            "long_skin",
            "Same 27 treated participants with complete follow-up. Each line connects one lesion measured against the initial nonlesional site (W0) and against the current nonlesional site (Now). Red lines mark a switch from a nonpositive gap to a positive gap. The other observations remain blue.",
            (11, 8, 3, 7),
        )
        week = g[3:]
        hzero(a)
        for _, q in long.iterrows():
            a.plot(
                [0, 1],
                [q["baseline" + week], q["current" + week]],
                c=RED if q["switch" + week] else BLUE,
                lw=0.8,
                alpha=0.67,
            )
        a.set_xticks([0, 1], ["W0", "Now"])
        a.set(ylabel="L − NL rank", xlim=(-0.16, 1.16), ylim=(-37, 37))
        s = grab("sk1_time_reference").set_index("week").loc[int(week)]
        topnote(a, pnum(s.q, "q"), 0.2)
        p.legs[-1][-1] += (
            " Paired t test of the reference change with BH across the two time points."
        )
    r = panelrow(199, 48, [55, 43, 43, 42])
    a = add(
        p,
        r[0],
        "Skin versus blood",
        "psort_tissue",
        "Whole blood and skin from 60 PSORT participants treated with adalimumab or ustekinumab (E-MTAB-14509). Lines indicate 95% intervals for skin change minus blood change at week 12. The six displayed programs all pass BH q < 0.05. Tissue and blood scores use the same genes.",
        (16, 8, 3, 11),
    )
    g = (
        get("psort_tissue")
        .query("group=='combined' and week==12")
        .sort_values("effect")
        .iloc[[0, 1, 2, 3, 4, 8]]
    )
    pin(a, ["IFN", "Chem.", "Cycle", "Myel.", "104", "ECM"])
    vzero(a)
    for i, w in enumerate(g.itertuples()):
        interval(a, i, [w.effect, w.lo, w.hi], RED if w.effect > 0 else BLUE)
    a.set(xlabel="Skin − blood")
    topnote(a, "q<0.05")
    for i, (k, lab0) in enumerate(
        [("IFN", "IFN"), ("Chemokines", "Chemokines"), ("Cycle", "Cycling")]
    ):
        a = add(
            p,
            r[i + 1],
            lab0,
            "psort_tissue",
            "Within-person difference in skin and blood changes for "
            + k
            + " at weeks 1 and 12. Top row is adalimumab with 28 participants. Bottom row is ustekinumab with 32 participants. Intervals are 95% t intervals.",
            (11, 8, 3, 11),
        )
        pin(a, ["Ada", "Ust"])
        vzero(a)
        for j, t in enumerate(["adalimumab", "ustekinumab"]):
            for v, week in enumerate([1, 12]):
                s = get("psort_tissue").query("group==@t and week==@week and program==@k").iloc[0]
                interval(a, j + (v - 0.5) * 0.36, ciarr(s), [BLUE, RED][v], sz=4)
                dotq(a, s.q)
        a.set(ylim=(1.5, -1.08), xlabel="Skin − blood")
        a.set_xlabel("Δ rank  ● q<0.05")
        p.legs[-1][-1] += " Filled dots denote q < 0.05 after BH correction."
        key(
            a,
            ["W1", "W12"],
            [BLUE, RED],
            n=2,
            loc="upper center",
            frameon=True,
            facecolor="white",
            framealpha=1,
            edgecolor="white",
        )
    writepages(p)


if __name__ == "__main__":
    S10()
