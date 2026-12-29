from draw import *
import sqlite3
from scipy.stats import spearmanr
from matplotlib.patches import FancyArrowPatch

hits = readx("hits2.tsv.gz")
major = hits.drop_duplicates(["gene", "cluster", "sign"])
ranks = major.sort_values("adj")
u = read(D / "omission_check.tsv")
v = read(D / "effects.tsv")
q = readx("recomputed.tsv")
q["p"] = q.p.astype(float)
dx = {**code, "03.05": "Nose", "06.02": "ADerm"}


def forest(a, y, l, h, lab, col=TEAL, xlabel="log2 FC", ms=15):
    nf(a, True)
    y, l, h = np.array(y), np.array(l), np.array(h)
    r = np.arange(len(y))
    a.hlines(r, l, h, lw=1, color=col)
    a.scatter(y, r, s=ms, c=col, zorder=3, edgecolors="white", lw=0.3)
    a.set(yticks=r, yticklabels=lab, xlabel=xlabel, ylim=(len(r) - 0.42, -0.58))
    a.xaxis.set_major_locator(MaxNLocator(3))
    a.tick_params(axis="y", length=0)


def measure():
    m = readx("anchors.tsv")
    t = m[m.cluster.isin(["MonoMac", "T", "B", "Plasma"]) & m.dx.isin(["01.02", "02.01", "09.01"])]
    with sqlite3.connect(f"file:{D}/genome.sqlite?mode=ro", uri=True) as db:
        g = pd.read_sql(
            "select gene,id,logFC,q from de where id in (" + ",".join(map(str, t.id)) + ")", db
        ).merge(t[["dx", "cluster", "id"]])
    save(g, "paired_de.tsv.gz")


def dots(a, z):
    for i in range(len(z)):
        for j in range(len(z.columns)):
            if z.iloc[i, j] < 0.05:
                a.text(
                    j,
                    i,
                    "*",
                    ha="center",
                    va="center",
                    weight="bold",
                    size=10,
                    path_effects=[pe.withStroke(linewidth=1.2, foreground="white")],
                )


def corner(a, q, key="q", x=1):
    a.text(x, 1.025, f"{key} = {q:.2g}", va="bottom", ha="right", transform=a.transAxes, size=9)


def eight():
    p = Page("F8", 247)
    L = []
    a = p.panel("A", (0, 0, 71, 68), "Shared response genes", (18, 9, 4, 15))
    h = ranks.copy()
    h["strength"] = -np.log10(h.adj) * h.sign
    for i, (cl, t) in enumerate(h.groupby("cluster", sort=False)):
        a.scatter(
            t.strength,
            i + np.random.default_rng(i).uniform(-0.22, 0.22, len(t)),
            s=15,
            c=LINE[cl.split(".")[0]],
            lw=0.22,
            edgecolors="#162c49",
            alpha=0.86,
        )
    nf(a, True)
    a.set(
        yticks=np.arange(h.cluster.nunique()),
        yticklabels=[short(k) for k in h.cluster.unique()],
        xlabel="Signed −log10 q",
    )
    a.invert_yaxis()
    L.append(
        (
            "hits2.tsv.gz",
            "All 96 discoveries from 77 genes. Within each assay and identity, contrasts entered in descending smaller-arm size, then total size and ID. Each diagnosis and source entered once. Directional partial conjunction tests used (m − 1) times the second-smallest one-sided P among m diagnoses. BH covered 1,386,754 tests across both directions and all identities. MNP, monocytes and macrophages.",
        )
    )
    a = p.panel("B", (71, 0, 52, 68), "PLAC8 in MNPs", (16, 11, 3, 15))
    m = hits.query("gene=='PLAC8' and cluster=='MonoMac'").sort_values("logFC", ascending=False)
    forest(a, m.logFC, m.lo, m.hi, [dx[k] for k in m.dx], np.where(m.logFC > 0, RED, BLUE))
    corner(a, m.adj.iloc[0])
    L.append(
        (
            "hits2.tsv.gz",
            "q tests recurrence across diagnoses. All selected PLAC8 monocyte and macrophage comparisons. Points give donor-level log2 fold changes, lines give 95% intervals. The highest-ranked recurrence combines blood SLE and ileal Crohn disease. Effects in periodontal tissue and other contexts vary.",
        )
    )
    a = p.panel("C", (123, 0, 60, 68), "STAT1", (18, 10, 3, 15))
    h = (
        hits[hits.gene == "STAT1"]
        .pivot(index="dx", columns="cluster", values="logFC")
        .rename(index=dx, columns=short)
    )
    mat(a, h, [-1, 1], div, 56, True)
    cb(p, 157, 2, 20, div, [-1, 1], [-1, 0, 1])
    dots(
        a,
        hits[hits.gene == "STAT1"]
        .pivot(index="dx", columns="cluster", values="q")
        .rename(index=dx, columns=short)
        .reindex_like(h),
    )
    L.append(
        (
            "hits2.tsv.gz",
            "Asterisks indicate within-contrast BH q < 0.05. STAT1 donor effects across four identities meeting the same recurrence criterion. Blank tiles indicate unavailable estimates. Colors saturate at ±1 log2 fold change. MNP 05 is the C1QA-positive macrophage subtype and overlaps the broad myeloid population.",
        )
    )
    g = readx("paired_de.tsv.gz")
    for i, (cl, one, two, syms) in enumerate(
        [
            ("MonoMac", "01.02", "02.01", ["PLAC8", "STAT1"]),
            ("B", "01.02", "02.01", ["SAMD9L", "STAT1"]),
            ("T", "01.02", "02.01", ["BATF", "IFI44"]),
            ("Plasma", "09.01", "02.01", ["PLD4", "IRF8"]),
        ]
    ):
        a = p.panel("DEFG"[i], (45.75 * i, 68, 45.75, 54), short(cl), (11, 10, 3, 13))
        w = (
            g[g.cluster == cl]
            .pivot(index="gene", columns="dx", values="logFC")[[one, two]]
            .dropna()
        )
        hh = w.index.isin(ranks[ranks.cluster == cl].gene)
        nf(a)
        nf(a, True)
        a.scatter(w[one], w[two], s=1.2, c="#A1B6CB", lw=0, alpha=0.67, rasterized=True)
        a.scatter(w.loc[hh, one], w.loc[hh, two], s=12, c=RED if i != 3 else BLUE, lw=0)
        a.set(xlabel=dx[one] + " (log2 FC)", ylabel="CD (log2 FC)")
        a.set_xlim((-6, 6) if i == 3 else (-4, 4))
        a.set_ylim(-4, 4)
        a.set_xticks([-5, 0, 5] if i == 3 else [-3, 0, 3])
        a.set_yticks([-3, 0, 3])
        a.text(0.99, 1.03, "q < 0.05", transform=a.transAxes, ha="right")
        for j, k in enumerate(syms):
            if k in w.index:
                a.annotate(
                    k,
                    xy=w.loc[k].tolist(),
                    xytext=(0.03 if j == 0 else 0.97, 0.88 if j == 0 else 0.07),
                    textcoords="axes fraction",
                    ha="left" if not j else "right",
                    arrowprops=dict(arrowstyle="-", color="black", lw=0.5),
                    bbox=dict(fc="white", ec="none", pad=0.2),
                )
        L.append(
            (
                "paired_de.tsv.gz",
                f"{cl}. Each point is a gene measured in {dx[one]} and CD. Colored points pass the atlas-wide directional recurrence test. The two axes illustrate estimates in these selected diagnoses. Values outside the plotted range remain in the table.",
            )
        )
    for i, (cl, other, t) in enumerate(
        [
            ("MonoMac", "MonoMac.01", "VCAN+ monocytes"),
            ("MonoMac", "MonoMac.05", "C1QA+ macrophages"),
            ("MonoMac", "MonoMac.06", "CDKN1C+ monocytes"),
        ]
    ):
        a = p.panel("HIJ"[i], (i * 61, 122, 61, 68), t, (18, 11, 2, 16))
        h = hits[hits.cluster == other]
        w = h.pivot(index="gene", columns="dx", values="logFC")
        w = w.reindex(h.groupby("gene").adj.min().sort_values().index).rename(columns=dx)
        mat(a, w, [-1.5, 1.5], div, 52, True)
        cb(p, 17 + i * 61 + 9, 128, 20, div, [-1.5, 1.5], [-1.5, 0, 1.5])
        L.append(
            (
                "hits2.tsv.gz",
                f"{t}. All recurring genes in {other}, displayed across all selected disease estimates. Unmeasured comparisons are blank. Colors show log2 fold change from −1.5 to 1.5. Parent and nested estimates share donors.",
            )
        )
        dots(a, h.pivot(index="gene", columns="dx", values="q").rename(columns=dx).reindex_like(w))
    for i, (ge, cl, title) in enumerate(
        [
            ("PLD4", "Plasma", "Plasma cells"),
            ("BATF", "T", "T cells"),
            ("SAMD9L", "B", "B cells"),
            ("ADM", "MonoMac.06", "MNP 06"),
        ]
    ):
        a = p.panel("KLMN"[i], (i * 45.75, 190, 45.75, 57), ge + " · " + title, (14.5, 11, 3.5, 13))
        h = hits[(hits.gene == ge) & (hits.cluster == cl)].sort_values("logFC")
        forest(a, h.logFC, h.lo, h.hi, h.dx.map(dx), np.where(h.logFC > 0, RED, BLUE))
        corner(a, h.adj.iloc[0])
        L.append(
            (
                "hits2.tsv.gz",
                f"{ge} in {cl}. Shown are all selected diagnoses with 95% intervals, including counterexamples. Recompute with “recur {ge} {cl}” in the portal. Disease-specific estimates are not all individually significant.",
            )
        )
    finish(
        p,
        L,
        "跨病种检索区分共同的 STAT1 信号与谱系偏好",
        "在固定技术和细胞身份后，77 个基因的 96 个方向性结果在至少两个疾病及不同来源获得支持。STAT1 在 B、T、单核和巨噬细胞大类及 C1QA⁺ 亚群均出现。浆细胞 PLD4 在克罗恩病和脓毒症下降，多发性硬化症的估计接近零。门户可以复算并追溯到来源。",
    )


def eleven():
    from scipy.stats import t as dist, false_discovery_control as bh

    for c, m, l0, h0, df in [
        ("all", "before", "l0", "h0", u.retained),
        ("omit", "after", "lo", "hi", u.retained - 1),
    ]:
        tstat = np.abs(u[m]) * 2 * dist.ppf(0.975, df) / (u[h0] - u[l0])
        u[c + "_p"] = 2 * dist.sf(tstat, df)
        u[c + "_q"] = bh(u[c + "_p"])
    save(u, "omission_p.tsv")
    p = Page("S11", 247)
    L = []
    for i, (ge, cl) in enumerate(
        [("PLAC8", "MonoMac"), ("STAT1", "MonoMac"), ("PLD4", "Plasma"), ("BATF", "T")]
    ):
        h = hits[(hits.gene == ge) & (hits.cluster == cl)].sort_values("pvalue")
        a = p.panel("ABCD"[i], (45.75 * i, 0, 45.75, 68), ge, (15, 11, 3, 13))
        r = q[(q.gene == ge) & (q.cluster == cl)].set_index("omitted")
        w = r.loc[["None", *h.dx]]
        a.barh(np.arange(len(w)), -np.log10(w.p), color=[BLUE] + [TEAL] * (len(w) - 1))
        a.set(yticks=range(len(w)), yticklabels=["Full", *h.dx.map(dx)], xlabel="−log10 P")
        a.invert_yaxis()
        a.xaxis.set_major_locator(MaxNLocator(3))
        corner(a, w.p.iloc[0], "Full P")
        L.append(
            (
                "recomputed.tsv",
                f"{ge} in {cl}. Directional two-disease partial conjunction P recomputed from the indexed donor models after removing the indicated diagnosis. Full is the original unadjusted statistic. Deletions are nested diagnostics.",
            )
        )
    v1 = v[v.split != "discovery"]
    for i, module in enumerate(["0102_Blood_12", "0102_Blood_03"]):
        t = v1[v1.module == module].sort_values("effect", ascending=False)
        a = p.panel("EG"[i], (i * 91.5, 68, 55, 54), "SLE · " + module[-2:], (23, 10, 3, 14))
        forest(a, t.effect, t.lo, t.hi, t.project.str[4:], BLUE, "Effect (SD)")
        a.set_yticks(
            np.arange(len(t)),
            [id[4:] + (" *" if float(prob) < 0.05 else "") for id, prob in zip(t.project, t.p)],
        )
        L.append(
            (
                D / "effects.tsv",
                f"{module}. Asterisks denote nominal two-sided P < 0.05. Held-out effects, one row per study with original 95% intervals. Neither display includes discovery data.",
            )
        )
        t = u[u.module == module].iloc[0]
        a = p.panel("FH"[i], (55 + i * 91.5, 68, 36.5, 54), "Recompute", (11, 11, 3, 14))
        nf(a)
        a.errorbar(
            [0, 1],
            [t.before, t.after],
            yerr=[[t.before - t.l0, t.after - t.lo], [t.h0 - t.before, t.hi - t.after]],
            fmt="o-",
            color=PURPLE,
            capsize=2,
        )
        a.set(xlim=(-0.45, 1.45), xticks=[0, 1], xticklabels=["All", "Omit"])
        a.yaxis.set_major_locator(MaxNLocator(4))
        a.text(0.5, 1.02, f"P {t.all_p:.2g} / {t.omit_p:.2g}", ha="center", transform=a.transAxes)
        L.append(
            (
                "omission_p.tsv",
                f"{module}. Two-sided t test P before and after deletion. Equal-source average and 95% t interval before and after excluding {t.excluded}, the largest validation study. Use “drop largest {module}” to reproduce the second estimate.",
            )
        )
    a = p.panel("I", (0, 122, 62, 63), "Module effects", (15, 10, 4, 14))
    nf(a)
    nf(a, True)
    a.plot([-2, 2], [-2, 2], lw=0.6, color="#264F70")
    a.scatter(u.before, u.after, s=10, c=np.where(u.reversed > 0, RED, BLUE), lw=0)
    a.set(xlabel="Full (SD)", ylabel="After omission")
    L.append(
        (
            D / "omission_check.tsv",
            "All 136 modules with at least three external sources. Thirteen (orange) change sign after excluding the largest. Redundant modules can reuse donors.",
        )
    )
    a = p.panel("J", (62, 122, 60, 63), "Interval change", (14, 10, 5, 14))
    a.scatter(
        u.fraction,
        (u.hi - u.lo) / (u.h0 - u.l0),
        s=11,
        c=np.where(u.sig0 != u.sig1, RED, PURPLE),
        lw=0,
    )
    a.set(xlabel="Omitted share", ylabel="Width ratio")
    a.set_yscale("log")
    a.set_yticks([1, 3, 10, 30], ["1", "3", "10", "30"])
    a.minorticks_off()
    L.append(
        (
            D / "omission_check.tsv",
            "Ratio of interval widths after versus before omission against the share of study units omitted. Orange indicates a change in whether the interval excludes zero.",
        )
    )
    a = p.panel("K", (122, 122, 61, 63), "Held-out studies", (15, 10, 3, 14))
    r = read(B / "validation/refit.tsv")
    r = r[~r.training]
    a.scatter(r["size"], r.effect, s=9, c=np.where(r.lo * r.hi > 0, BLUE, "#AECAC9"), lw=0)
    nf(a)
    a.set(xlabel="Study units", ylabel="Effect (SD)")
    a.set_xscale("log")
    a.set_xticks([10, 50, 200], ["10", "50", "200"])
    a.minorticks_off()
    L.append(
        (
            B / "validation/refit.tsv",
            "Held-out cohort estimates reconstructed for the bulk benchmark. Dark blue denotes intervals excluding zero. The same sources can enter several tasks.",
        )
    )
    r = read(B / "validation/scores.tsv")
    a = p.panel("L", (0, 185, 75, 62), "Query families", (22, 11, 3, 18))
    t = r[r.family != "Abstain"].pivot_table(
        index="family", columns="style", values="correct", aggfunc="mean"
    )[["Command", "English", "Chinese"]]
    mat(a, t, [0, 1], seq, 42, True)
    cb(p, 48, 187, 19, seq, [0, 1])
    L.append(
        (
            B / "validation/scores.tsv",
            "Internal six-task benchmark of the frozen family matching engine. Heatmap gives exact match among answerable tasks by family and phrasing. English and Chinese are paraphrases. The new recurrence command was checked separately.",
        )
    )
    a = p.panel("M", (75, 185, 52, 62), "Query outcomes", (13, 10, 3, 16))
    n = (
        r[r.family != "Abstain"]
        .groupby("style")
        .correct.agg(["sum", "size"])
        .reindex(["Command", "English", "Chinese"])
    )
    a.bar(range(3), n["size"], color="#F8C9B4")
    a.bar(range(3), n["sum"], color=TEAL)
    a.set(xticks=range(3), xticklabels=["Cmd", "EN", "ZH"], ylabel="Questions")
    L.append(
        (
            B / "validation/scores.tsv",
            "Teal, completely correct. Peach, unsupported. Of 100 answerable tasks, 50/50 commands, 14/25 English and 6/25 Chinese paraphrases passed. The 20 guard cases passed separately, for 90/120 in total.",
        )
    )
    a = p.panel("N", (127, 185, 56, 62), "Source removal", (13, 10, 3, 16))
    n = (
        r[r.family.isin(["Largest", "Omission"])]
        .groupby("style")
        .correct.agg(["sum", "size"])
        .reindex(["Command", "English", "Chinese"])
    )
    a.bar(range(3), n["size"], color="#F8C9B4")
    a.bar(range(3), n["sum"], color=TEAL)
    a.set(xticks=range(3), xticklabels=["Cmd", "EN", "ZH"], ylabel="Queries")
    L.append(
        (
            B / "validation/scores.tsv",
            "Omission tasks require both the numerical estimate and exact retained sources. Same color convention. These developer-written questions are an internal check.",
        )
    )
    finish(
        p,
        L,
        "相同的来源剔除操作对不同模块的影响不同",
        "系统性红斑狼疮血液模块 12 去掉 GSE185047 后，均值从 0.95 升到 1.10 SD，区间仍高于零。模块 03 均值相近但区间跨零。旧版冻结测试为 90/120。新版另复算 96 项跨病种结果和 702 个删除对照。",
    )


if __name__ == "__main__":
    if not (U / "paired_de.tsv.gz").exists():
        measure()
    eight()
    eleven()
    record("db")
