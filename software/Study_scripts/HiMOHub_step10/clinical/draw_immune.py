from render import *

C = "GSE345981"
T = "CELLxGENE/f2b69d9b-9f75-4a76-8c50-e44774680a7d"
B = "CELLxGENE/ee782eb7-51c5-4742-ad1c-fb52ebea9719"


def s7():
    p = Page("S7", height=239)
    c = get("cite_summary")
    labs = ["T", "B", "NK", "MonoMac"]
    f = ["CD3", "CD8", "CD127", "CD19", "CD20", "CD56", "CD14"]
    for j, (u, t, leg) in enumerate(
        [
            ("RNA_positive", "RNA detection (%)", "Fraction of cells with at least one RNA count."),
            (
                "gt_isotype",
                "Antibody signal above isotype (%)",
                "Fraction with more antibody counts than the same-cell mouse IgG1 control. The assay background differs across antibodies, so this threshold is descriptive.",
            ),
        ]
    ):
        ax = add(
            p,
            (91 * j, 0, 91 + j, 50),
            t,
            C,
            "cite_summary",
            leg
            + " Among libraries with at least 20 cells per group, medians use all 16 for T, B and NK cells and 10 for monocytes/macrophages. There were 60,213 joint-QC cells with named atlas assignments in this multiple sclerosis study and its controls.",
            (24, 9, 5, 8),
        )
        z = c.groupby(["antibody", "lineage"])[u].median().unstack().loc[f, labs]
        lbl = c.groupby("antibody").gene.first().loc[f].values if not j else f
        draw_hm(
            ax,
            z * 100,
            ["T", "B", "NK", "Myeloid"],
            lbl,
            [0, 100],
            LinearSegmentedColormap.from_list("aa", ["#F3F8FB", PAL[15] if not j else "#78BCA9"]),
            fmt=".0f",
        )
    ax = add(
        p,
        (0, 50, 102, 49),
        "Surface classification by library",
        C,
        "cite_auc",
        "AUROC when classifying RNA-defined T cell subsets with 41 non-control antibodies or a marker comparator. The comparator is CD4 plus CD8, CD45RO, CD57 or CD25 in row order. Each line joins results for the same held-out library. At least ten cells per class were required in that library. Class-balanced ridge logistic regression was trained in the other libraries. Library holdout does not establish transfer to unrelated cohorts.",
        (33, 9, 4, 12),
    )
    scores = get("cite_auc")
    for i, (label, k) in enumerate(
        [
            ("CD8 vs CD4", "CD4/8"),
            ("T.04 vs T.03", "CD45RO"),
            ("T.07 vs T.05", "CD57"),
            ("T.09 vs T.04", "CD25"),
        ]
    ):
        sub = scores[scores.contrast == label].pivot(
            index="library", columns="features", values="auroc"
        )
        yy = np.linspace(-0.26, 0.26, len(sub)) + i
        ax.hlines(yy, sub[k], sub["all"], color="black", lw=0.46, alpha=0.42)
        for key0, col in zip([k, "all"], [GOLD, PURPLE]):
            ax.scatter(sub[key0], yy, s=10, color=col, lw=0.18, ec="white", zorder=3)
    ax.axvline(0.5, ymax=0.82, c="black", ls=(0, (3, 3)), lw=0.65)
    pin(ax, ["CD8 vs CD4", "T.04 vs T.03", "T.07 vs T.05", "T.09 vs T.04"])
    ax.set(xlim=(0.46, 1.04), ylim=(3.5, -1.26), xlabel="Held-out AUROC")
    key(ax, ["Marker comparator", "41 antibodies"], [GOLD, PURPLE], loc="upper center", n=2)
    ax = add(
        p,
        (102, 50, 81, 49),
        "Plasmablasts among B cells",
        "ImmunAID",
        "flow_sens",
        "Flow cytometry and mass spectrometry were paired for 114 participants. Two proteins met BH q < 0.05 across 1,130 tests. Partial correlations adjust for age, sex, diagnosis and treatment. Their rank counterparts show a marked sensitivity for IGHG2.",
        (19, 9, 4, 12),
    )
    e = get("flow_sens")
    ax.axvline(0, ymax=0.75, c="black", ls=(0, (3, 3)), lw=0.75)
    for i, k in enumerate(["CD44", "IGHG2"]):
        a = e[e.gene == k].iloc[0]
        ax.plot([a.partial_r, a.rank_partial_r], [i, i], c="black", lw=1)
        ax.scatter([a.partial_r, a.rank_partial_r], [i, i], s=25, c=[BLUE, TEAL], zorder=3)
    pin(ax, ["CD44", "IGHG2"])
    ax.set(xlim=(-0.52, 0.51), ylim=(1.5, -0.95), xlabel="Partial correlation")
    key(ax, ["Pearson", "Rank"], [BLUE, TEAL], loc="upper center", n=2)
    ax = add(
        p,
        (0, 99, 91, 47),
        "Baseline repertoire richness",
        T + ", " + B,
        "rarefaction",
        "Expected distinct clonotypes after sampling without replacement within each systemic lupus erythematosus (SLE) library. Thin lines are participants, thick lines are medians. The comparison requires at least 100 receptor-bearing cells, with 11 T cell and seven B lineage libraries at baseline.",
        (15, 9, 4, 12),
    )
    z = get("rarefaction").query("visit=='Base'")
    for k, col in zip(["TCR", "BCR"], [BLUE, RED]):
        y = z[z.assay == k].pivot(index="depth", columns="donor", values="expected")
        ax.plot(y.index, y, c=col, lw=0.66, alpha=0.38)
        ax.plot(y.index, y.median(axis=1), c=col, lw=1.64)
    ax.set(xlim=(5, 105), ylim=(0, 104), xlabel="Cells sampled", ylabel="Expected clones")
    key(ax, ["TCR", "BCR"], [BLUE, RED], loc="upper left")
    ax = add(
        p,
        (91, 99, 92, 47),
        "Expanded T cell clones",
        T,
        "expansion",
        "Baseline differences in log-normalized expression scores between expanded and singleton TCR clones, first averaged by clone within each subset. Points represent participants with at least five clones per group. Bars mark medians. Shown are the three subsets with at least ten eligible participants. Clonotype labels are interpreted within library only.",
        (15, 9, 4, 8),
    )
    z = get("expansion").query("visit=='Base'")
    hzero(ax)
    for j, k in enumerate(["T.05", "T.07", "T.10"]):
        for i, (r, c0) in enumerate([("Cyt", RED), ("IFN", TEAL)]):
            a = z[(z.cluster == k) & (z.panel == r)]["diff"].values
            x = j + 0.36 * (i - 0.5)
            ax.scatter(x + rng.uniform(-0.1, 0.1, len(a)), a, s=11, color=c0, lw=0.15, ec="white")
            ax.hlines(np.median(a), x - 0.15, x + 0.15, color="black", lw=1.35)
    ax.set_xticks([0, 1, 2], ["T.05", "T.07", "T.10"])
    ax.set(ylim=(-0.44, 0.76), xlim=(-0.56, 2.55), ylabel="Expanded − singleton")
    key(ax, ["Cytotoxicity", "IFN"], [RED, TEAL], loc="upper center", n=2)
    a = get("diversity")
    for j, (name, src, cohort, col) in enumerate(
        [("TCR", T, ["Base", "D28", "M3"], BLUE), ("BCR", B, ["Base", "M3"], RED)]
    ):
        leg = (
            "Baseline and day 28 are available for 11 participants and month 3 for ten."
            if not j
            else "Seven baseline and five month 3 libraries meet the depth threshold. Only three people have both visits. Day 28 had no eligible BCR samples."
        )
        ax = add(
            p,
            (91 * j, 146, 91 + j, 44),
            name + " diversity during follow-up",
            src,
            "diversity",
            "Expected number of different clonotypes in 100 sampled cells. Lines join the same person across visits. "
            + leg
            + " The time courses are descriptive. Receptor identifiers do not track clones across visits.",
            (15, 9, 4, 8),
        )
        z = a[a.assay == name].pivot(index="donor", columns="visit", values="expected100")[cohort]
        xx = np.arange(len(cohort))
        ax.plot(xx, z.values.T, c=col, alpha=0.58, lw=0.91, marker="o", ms=4, mew=0.28, mec="white")
        ax.set_xticks(xx, ["Baseline", "Day 28", "Month 3"] if not j else ["Baseline", "Month 3"])
        ax.set(
            xlim=(-0.27, len(cohort) - 0.73),
            ylim=(44, 102) if not j else (92, 100.5),
            ylabel="Clones per 100 cells",
        )
    z = rd("clone_tests")
    for j, k in enumerate(["Cyt", "IFN"]):
        ax = add(
            p,
            (70 * j, 190, 70, 49),
            ["Cytotoxicity", "IFN"][j] + " by visit",
            T,
            "clone_tests",
            "Mean within-person expression difference, expanded minus singleton clones. Asterisks denote BH q < 0.05 over 18 exact paired signed-rank tests. The three T cell subsets were selected by baseline donor coverage. The same participants may contribute to multiple time points.",
            (13, 9, 3, 12),
        )
        u = z[z.score == k].set_index(["cluster", "visit"])
        w = np.array(
            [
                [u.loc[(a, b), "mean"] for b in ["Base", "D28", "M3"]]
                for a in ["T.05", "T.07", "T.10"]
            ]
        )
        q = np.array(
            [[u.loc[(a, b), "q"] for b in ["Base", "D28", "M3"]] for a in ["T.05", "T.07", "T.10"]]
        )
        draw_hm(
            ax,
            w,
            ["Base", "Day 28", "Mo 3"],
            ["T.05", "T.07", "T.10"],
            [-0.41, 0.41],
            divpal("#74AED2", "#F58F72"),
            zlabels=[
                [f"{v:.2f}" + ("*" if sig < 0.05 else "") for v, sig in zip(vv, qq)]
                for vv, qq in zip(w, q)
            ],
        )
        ax.set_xlabel("Expanded − singleton")
    ax = add(
        p,
        (140, 190, 43, 49),
        "GZMK+ CD8",
        T,
        "expansion",
        "Cytotoxicity score differences within each donor at the three visits for T.05 GZMK-positive effector memory-like CD8 T cells. Lines join donors with repeated measurements. Repertoire assignments are specific to each visit.",
        (12, 9, 2, 7),
    )
    e = (
        get("expansion")
        .query('cluster=="T.05" and panel=="Cyt"')
        .pivot(index="donor", columns="visit", values="diff")[["Base", "D28", "M3"]]
    )
    hzero(ax)
    ax.plot(range(3), e.T.values, color=RED, alpha=0.63, lw=0.72, marker="o", ms=2)
    ax.set_xticks(range(3), ["0", "28", "90"])
    ax.set_ylabel("Δ cytotoxicity")
    ax.set_xticks(range(3), ["B", "D28", "M3"])
    p.save()


if __name__ == "__main__":
    s7()
    write()
