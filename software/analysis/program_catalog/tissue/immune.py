from common import *

C = "GSE345981"
T = "CELLxGENE/f2b69d9b-9f75-4a76-8c50-e44774680a7d"
B = "CELLxGENE/ee782eb7-51c5-4742-ad1c-fb52ebea9719"


def immune():
    p = Sheet("S7", height=242)
    a = p.ax(
        "A",
        (0, 0, 66, 64),
        "Surface proteins",
        (18, 9, 13, 14),
        "cite_summary",
        C,
        "Median library-level mean centered log ratio for surface markers in RNA-defined lineages from a multiple sclerosis study with controls. A minimum of 20 cells was required in each library and lineage. MNP indicates monocytes and macrophages. PC indicates plasma cells.",
    )
    t = load("cite_summary")
    z = t.pivot_table("mean_clr", "antibody", "lineage", aggfunc="median").loc[
        ["CD3", "CD8", "CD127", "CD27", "CD19", "CD20", "CD56", "CD57", "CD14", "HLA-DR", "CD44"],
        ["T", "B", "Plasma", "NK", "MonoMac", "Platelet"],
    ]
    heat(a, z, ["T", "B", "PC", "NK", "MNP", "Plt"], z.index, 2, rot=48)
    a = p.ax(
        "B",
        (66, 0, 64, 64),
        "RNA-defined T cell subsets",
        (22, 14, 4, 12),
        "cite_auc protein_class",
        C,
        "Library holdout classification of T cell identities using 41 antibodies or a marker comparator. Contrasts are CD8 versus CD4, LTB+ memory versus LEF1+ naive-like, FGFBP2+ versus GZMK+ CD8, and FOXP3+ versus memory CD4. Comparators are CD4/CD8, CD45RO, CD57 and CD25. Lines connect the same held-out library. Training folds overlap.",
    )
    z = load("cite_auc")
    tasks = ["CD8 vs CD4", "T.04 vs T.03", "T.07 vs T.05", "T.09 vs T.04"]
    labs = ["CD8/4", "04/03", "07/05", "09/04"]
    for j, (k, h) in enumerate(zip(tasks, ["CD4/8", "CD45RO", "CD57", "CD25"])):
        v = z[z.contrast == k].pivot(index="library", columns="features", values="auroc")
        y = np.linspace(-0.29, 0.29, len(v)) + 3 - j
        a.hlines(y, v[h], v["all"], lw=0.44, color=INK, alpha=0.46)
        dots(a, v[h], y, GOLD, 9)
        dots(a, v["all"], y, PURPLE, 9)
    a.set_yticks(np.arange(4)[::-1], labs)
    a.set_xlabel("Held-out AUROC")
    key(a, [("Marker", GOLD), ("Panel", PURPLE)], x=0.4)
    a = p.ax(
        "C",
        (130, 0, 53, 64),
        "Held-out batches",
        (15, 13, 4, 12),
        "cite_batch",
        C,
        "Whole batches were held out in turn, using the same four RNA contrasts as in B. Each point shows one batch. AUROC for T.07 versus T.05 spanned 0.864 to 0.947.",
    )
    z = load("cite_batch").pivot(index="contrast", columns="batch", values="auroc").loc[tasks]
    for j, c in enumerate([TEAL, PURPLE, RED]):
        a.plot(np.arange(4), z.values[:, j], c=c, lw=0.8, marker="o")
    a.set_xticks(range(4), labs, rotation=40, ha="right")
    a.set_ylabel("Batch AUROC")
    a.set_ylim(0.81, 1.01)
    key(a, [("1", TEAL), ("2", PURPLE), ("3", RED)], x=0.4, ncol=3)
    a = p.ax(
        "D",
        (0, 64, 57, 59),
        "Plasma proteins",
        (14, 9, 4, 12),
        "flow",
        "ImmunAID",
        "Five flow cytometry populations were compared with 226 proteins in 114 participants adjusting for age, sex, diagnosis and treatment. CD44 and IGHG2 pass BH q < 0.05 over 1,130 tests for plasmablast proportions among B cells. Color identifies these two associations.",
    )
    t = load("flow")
    y = -np.log10(t.p)
    a.scatter(t.partial_r, y, s=5, lw=0, c=PAL[15], alpha=0.67)
    for k, c, xy in [("CD44", RED, (0.13, 4.85)), ("IGHG2", TEAL, (-0.23, 4.36))]:
        v = t[(t.fdr < 0.05) & (t.gene == k)]
        dots(a, v.partial_r, y[v.index], c)
        a.text(*xy, k, va="center", ha="center")
    a.set(xlabel="Partial r", ylabel="−log10 P", xlim=(-0.48, 0.48), ylim=(0, 5.4))
    a = p.ax(
        "E",
        (57, 64, 65, 59),
        "Plasmablasts",
        (18, 14, 4, 12),
        "flow_sens flow",
        "ImmunAID",
        "Adjusted Pearson and rank partial correlations are shown alongside descriptive correlations within health, Behçet disease and Still disease. The IGHG2 result is rank-sensitive.",
    )
    z = load("flow_sens").set_index("gene").loc[["CD44", "IGHG2"]]
    for j, c in enumerate([RED, TEAL]):
        y = np.arange(5)[::-1] + 0.16 * (1 - 2 * j)
        x = z.iloc[j][["partial_r", "rank_partial_r", "healthy_r", "behcet_r", "still_r"]].to_numpy(
            float
        )
        a.hlines(y, 0, x, lw=1.1, color=c)
        dots(a, x, y, c, 16)
    a.set_yticks(range(5), ["Still", "Behçet", "Healthy", "Rank", "Base"])
    a.set_xlabel("Correlation")
    div0(a, "x")
    key(a, [("CD44", RED), ("IGHG2", TEAL)], x=0.45)
    a = p.ax(
        "F",
        (122, 64, 61, 59),
        "SLE repertoires",
        (14, 10, 4, 12),
        "rarefaction",
        T + ", " + B,
        "Expected distinct clones after drawing cells without replacement in baseline SLE libraries. Thin lines are individuals, thick lines are medians among 11 TCR and seven BCR libraries with ≥100 receptor-bearing cells. T and B libraries do not all share donors.",
    )
    z = load("rarefaction").query("visit=='Base'")
    for r, c in [("TCR", BLUE), ("BCR", RED)]:
        x = z[z.assay == r].pivot(index="depth", columns="donor", values="expected")
        a.plot(x.index, x.values, c=c, alpha=0.35, lw=0.7)
        a.plot(x.index, x.median(axis=1), c=c, lw=1.8)
    a.set(xlim=(5, 105), ylim=(0, 104), xlabel="Cells sampled", ylabel="Distinct clones")
    key(a, [("TCR", BLUE), ("BCR", RED)], x=0.03, y=0.98, ncol=1, loc="upper left")
    visits = ["Base", "D28", "M3"]
    labs = ["B", "D28", "M3"]
    e = load("expansion")
    for j, (c, s) in enumerate(zip([RED, BLUE, TEAL], ["T.05", "T.07", "T.10"])):
        a = p.ax(
            "GHI"[j],
            (61 * j, 123, 61, 59),
            ["GZMK+ CD8", "FGFBP2+ CD8", "FGFBP2+ CD8"][j] + " (" + s + ")",
            (15, 14, 4, 12),
            "expansion clone_tests",
            T,
            "Numbers above each visit give BH q for cytotoxicity. Within each SLE donor and visit, average expression scores across expanded versus singleton TCR clones. Require five clones per arm. Points denote individuals and bars denote medians. B, D28 and M3 are baseline, day 28 and month 3. Clone IDs apply only within the library. "
            + [
                "GZMK+ CD8 showed higher cytotoxicity across all three visits under BH correction for 18 tests.",
                "T.07 showed higher cytotoxicity at day 28 and month 3.",
                "T.10 showed higher cytotoxicity at day 28.",
            ][j],
        )
        for i, k in enumerate(["Cyt", "IFN"]):
            for jj, v in enumerate(visits):
                x = e[(e.visit == v) & (e.panel == k) & (e.cluster == s)]["diff"]
                xx = jj + 0.20 * (i * 2 - 1)
                if i == 0:
                    q = (
                        load("clone_tests")
                        .query("cluster==@s and score==@k and visit==@v")
                        .q.iloc[0]
                    )
                    a.text(
                        jj,
                        1.055,
                        ("%.4f" % q if 0.0499 < q < 0.0505 else "%.3f" % q),
                        ha="center",
                        va="center",
                    )
                dots(a, xx + rng.uniform(-0.10, 0.10, len(x)), x, c if i == 0 else PAL[1], 13)
                a.hlines(x.median(), xx - 0.15, xx + 0.15, color="black", lw=1.25, zorder=6)
        div0(a, "y")
        a.set_xticks(range(3), labs)
        a.set_ylabel("Expanded − single")
        a.set_ylim(-0.47, 1.18)
        key(a, [("Cytotoxicity", c), ("IFN", PAL[1])], x=0.42)
    for j, k in enumerate(["T.05", "T.07"]):
        a = p.ax(
            "JK"[j],
            (46 * j, 182, 46, 60),
            k + " score",
            (15, 9, 4, 12),
            "expansion clonal_visits",
            T,
            "Black segments indicate the median and colored lines show expanded minus singleton cytotoxicity score in "
            + k
            + ". Lines connect the same person across repeated visits. The Friedman test uses donors with all three visits, with BH over three subsets. These scores do not trace individual clones through time.",
        )
        v = e[(e.cluster == k) & (e.panel == "Cyt")].pivot(
            index="donor", columns="visit", values="diff"
        )[visits]
        a.plot(np.arange(3), v.values.T, lw=0.85, marker="o", ms=2, c=[RED, BLUE][j], alpha=0.65)
        a.plot(range(3), v.median(axis=0), lw=1.45, c="black")
        div0(a, "y")
        a.set_xticks(range(3), labs)
        a.set_ylabel("Δ score")
        a.set_ylim(-0.43, 1.01)
    a = p.ax(
        "L",
        (92, 182, 47, 60),
        "Matched SLE",
        (13, 10, 4, 12),
        "expansion clone_states",
        T,
        "Difference in cytotoxicity score by clonal expansion in matched visits of T.05 and T.07, averaged within each of 11 participants. Mean contrast 0.230, paired signed-rank BH q = 0.029 across six comparisons.",
    )
    u = (
        e.query("panel=='Cyt'")
        .pivot(index=["donor", "visit"], columns="cluster", values="diff")[["T.05", "T.07"]]
        .dropna()
        .groupby(level=0)
        .mean()
    )
    a.plot([0, 1], u.values.T, color=PURPLE, marker="o", ms=3, lw=0.8)
    a.set_xticks([0, 1], ["T.05", "T.07"])
    a.set_xlim(-0.24, 1.24)
    a.set_ylabel("Δ cytotoxicity")
    div0(a, "y")
    a = p.ax(
        "M",
        (139, 182, 44, 60),
        "Subset gap",
        (13, 10, 4, 12),
        "clone_states expansion",
        T,
        "Each point gives a donor-specific difference in expansion-associated cytotoxicity score between T.05 and T.07. Donors are sorted by the difference. The dotted horizontal line marks the mean.",
    )
    w = np.sort(u["T.05"] - u["T.07"])
    a.bar(np.arange(11) + 1, w, color=np.where(w > 0, TEAL, PURPLE))
    a.axhline(w.mean(), color=INK, lw=0.8, ls="--")
    div0(a, "y")
    a.set_xticks([1, 6, 11])
    a.set_xlabel("Donor")
    a.set_ylabel("T.05 − T.07")
    note(p, "D", "q < 0.05")
    note(p, "E", "Base q < 0.03")
    note(p, "G", "Cyt. q")
    note(p, "H", "Cyt. q")
    note(p, "I", "Cyt. q")
    note(p, "J", "q = 0.354")
    note(p, "K", "q = 0.497")
    note(p, "L", "q = 0.029")
    note(p, "M", "q = 0.029")
    p.save()


if __name__ == "__main__":
    immune()
