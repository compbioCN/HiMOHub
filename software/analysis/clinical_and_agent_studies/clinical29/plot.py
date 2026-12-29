"""Single-panel vector exports + publication-size composites, checked from their PDF glyphs."""

from read import *
from himofig import Page, BLUE, RED, TEAL, PURPLE, GOLD, PAL, mpl, plt
from matplotlib.lines import Line2D
from qa_pdf import audit


def t(name):
    return pd.read_table(O / f"Clinical29_{name}.tsv")


def finish(p):
    p.save()
    issues, docs, _ = audit(p.name, W.parent / "output")
    print(issues[:12])
    pd.DataFrame(docs, columns="file chars fonts min max rasters dpi margin".split()).to_csv(
        P / (p.name + "_audit.tsv"), sep="\t", index=False
    )
    pd.DataFrame(issues).to_csv(P / (p.name + "_flags.tsv"), sep="\t", index=False)


def leg(a, labels, colors, markers="ooo"):
    a.legend(
        [Line2D([], [], marker=m, ls="", ms=5, c=c) for c, m in zip(colors, markers)],
        labels,
        loc="lower center",
        bbox_to_anchor=(0.5, 1.015),
        ncol=len(labels),
        handletextpad=0.2,
        handlelength=0.85,
        columnspacing=0.7,
        borderaxespad=0,
    )


def sig(q):
    return "<0.001" if q < 0.001 else f"{q:.3f}"


def forest(a, d, x, labels, limits, ticks, xlab, col, ref=0):
    a.axvline(ref, c="k", ls="--", lw=0.65, zorder=0)
    a.set(
        xticks=ticks,
        xlim=limits,
        ylim=(len(d) - 0.4, -0.6),
        yticks=range(len(d)),
        yticklabels=labels,
        xlabel=xlab,
    )
    a.spines["left"].set_visible(False)
    a.tick_params(axis="y", length=0)
    for i, (_, r) in enumerate(d.iterrows()):
        a.plot([r.lo, r.hi], [i, i], color=col[i], lw=1.3)
        a.plot(r[x], i, "o", c=col[i], ms=4.6)
        a.text(1.025, i, sig(r.q), ha="left", va="center", transform=a.get_yaxis_transform())
    a.text(1.025, 1.005, "q", ha="left", va="bottom", transform=a.transAxes, weight="bold")


names = ["IFN", "S100", "A8/A9"]
cols = [PURPLE, RED, TEAL]


def s93():
    p = Page("S93", 245)
    for j, (c, l, key) in enumerate(
        [("A", "MSCCR (385)", "All"), ("B", "Endoscopic remission (111)", "Remission")]
    ):
        a = p.panel(c, (j * 92, 0, 91, 49), l, (15, 14, 5, 11))
        r = t("regions")
        r = r[(r.scope == key) & r.target.eq("Target region")]
        col = [RED, TEAL, BLUE]
        for i, k in enumerate(["Local", "Other", "Blood"]):
            b = r[r.score == k].set_index("panel").loc[names]
            x = np.arange(3) + (i - 1) * 0.19
            a.vlines(x, b.lo, b.hi, color=col[i], lw=1.3)
            a.plot(x, b.auc, ls="", marker="osD"[i], ms=4.5, color=col[i])
        a.axhline(0.5, c="k", lw=0.7, ls="--", zorder=0)
        a.set(
            xticks=range(3),
            xticklabels=names,
            xlim=(-0.5, 2.5),
            ylim=(0.23, 1.02),
            yticks=[0.3, 0.5, 0.7, 0.9],
            ylabel="Regional AUROC",
        )
        leg(a, ["Same site", "Other site", "Blood"], col, "osD")
    for j, (c, name) in enumerate([("C", "S100"), ("D", "IFN")]):
        a = p.panel(c, (j * 92, 49, 91, 48), name + " response", (27, 10, 15, 11))
        u = t("transfer")
        u = u[(~u.match_remote) & u.panel.eq(name)]
        forest(
            a,
            u,
            "difference",
            ["MSCCR", "Remission", "IBDome", "GSE100833", "GSE139179"],
            (-0.18, 0.75),
            [-0.1, 0.1, 0.3, 0.5, 0.7],
            "Same − other (AUROC)",
            [RED if name == "S100" else PURPLE] * len(u),
        )
    for j, (c, name) in enumerate([("E", False), ("F", True)]):
        a = p.panel(
            c,
            (j * 92, 97, 91, 48),
            ["Matched target site", "Both sites matched"][j],
            (27, 10, 15, 11),
        )
        u = t("specificity")
        u = u[(u.match_remote == name) & u.panel.eq("S100")]
        forest(
            a,
            u,
            "difference",
            ["MSCCR", "Remission", "IBDome", "GSE100833", "GSE139179"],
            (-0.32, 0.44),
            [-0.3, -0.15, 0, 0.15, 0.3],
            "S100 − IFN (AUROC gap)",
            [BLUE] * len(u),
        )
    for j, (c, name) in enumerate([("G", "Any region"), ("H", "Third region")]):
        a = p.panel(
            c,
            (j * 92, 145, 91, 56),
            ["Activity at any sampled site", "Activity at an omitted site"][j],
            (26, 10, 15, 11),
        )
        r = t("sampling")
        r = r[(r.target == name) & r.left.str.startswith("Two") & ~r.right.eq("Blood")]
        forest(
            a,
            r,
            "difference",
            ["All · " + k for k in names] + ["Rem · " + k for k in names],
            (-0.1, 0.24),
            [-0.1, 0, 0.1, 0.2],
            "Two − one (AUROC)",
            cols * 2,
        )
        a.axhline(2.5, c="#ccd8dd", lw=0.7, zorder=0)
    for j, (c, name) in enumerate([("I", "MSCCR"), ("J", "GSE100833")]):
        a = p.panel(
            c,
            (j * 92, 201, 91, 44),
            ["MSCCR · blood (193)", "GSE100833 · blood (51)"][j],
            (22, 10, 15, 11),
        )
        r = t("extent")
        r = r[(r.study == name) & r.model.eq("Adjusted")]
        forest(
            a,
            r,
            "beta",
            names + ["S100 − IFN"],
            (-1.45, 1.45),
            [-1, -0.5, 0, 0.5, 1],
            "Multiple − one active site (SD)",
            cols + [BLUE],
        )
    finish(p)


def s94():
    p = Page("S94", 227)
    frames = pd.read_pickle(P / "longitudinal.pkl")
    d = t("change")
    s = "GSE73661"
    r = "GSE150961"
    for j, sid in enumerate([s, r]):
        m = frames[sid]
        for i, l in enumerate(names):
            c = "ABCDEF"[i + j * 3]
            a = p.panel(
                c,
                (i * 61, j * 51, 61, 51),
                ["GEMINI", "PROTECT"][j] + " · " + l,
                (13 if not i else 10, 9, 4, 9),
            )
            y = m.pivot(index="person", columns="visit", values=l)[["W0", "W52"]].dropna().values
            q = d.query("study==@sid and group=='All pairs' and panel==@l").q.item()
            a.plot(
                [0, 1],
                y.T,
                c=cols[i],
                alpha=0.35 if j == 0 else 0.18,
                lw=0.83,
                marker="o",
                ms=2.1,
                mew=0,
            )
            a.plot([0, 1], y.mean(0), c="k", ms=4.3, marker="o", lw=1.8)
            a.set(
                xticks=[0, 1],
                xticklabels=["Baseline", "Week 52"],
                xlim=(-0.31, 1.31),
                ylim=(-5.7, 5.7),
                yticks=[-4, -2, 0, 2, 4],
            )
            if not i:
                a.set_ylabel("Score (SD)")
            a.text(
                0.5,
                0.94,
                "q " + ("< 0.001" if q < 0.001 else "= " + sig(q)),
                transform=a.transAxes,
                ha="center",
                va="top",
            )
    for j, (c, name) in enumerate([("G", "Mayo 0-1"), ("H", "Mayo 2-3")]):
        a = p.panel(
            c,
            (j * 92, 102, 91, 56),
            ["GEMINI · Mayo 0–1 (13)", "GEMINI · Mayo 2–3 (6)"][j],
            (21, 11, 15, 13),
        )
        u = d[(d.study == s) & d.group.eq(name)]
        forest(
            a,
            u,
            "delta",
            names + ["S100 − IFN", "A8/A9 − IFN"],
            (-2.7, 2.1),
            [-2, -1, 0, 1, 2],
            "Week 52 − baseline (SD)",
            cols + [RED, TEAL],
        )
    a = p.panel("I", (0, 158, 91, 69), "GEMINI · endoscopic groups", (21, 12, 15, 14))
    u = t("contrast")
    forest(
        a,
        u,
        "difference",
        names + ["S100 − IFN", "A8/A9 − IFN"],
        (-2.7, 1.3),
        [-2, -1, 0, 1],
        "Change in Mayo 0–1 vs 2–3 (SD)",
        cols + [RED, TEAL],
    )
    a = p.panel("J", (92, 158, 91, 69), "PROTECT · colectomy (21 of 331)", (26, 12, 15, 14))
    u = t("colectomy")
    forest(
        a,
        u,
        "odds_ratio",
        ["Raw · " + k for k in names] + ["Adj · " + k for k in names],
        (0.45, 3.75),
        [0.5, 1, 2, 3],
        "Odds ratio per SD",
        cols * 2,
        1,
    )
    a.axhline(2.5, c="#ccd8dd", lw=0.7, zorder=0)
    finish(p)


if __name__ == "__main__":
    s93()
    s94()
