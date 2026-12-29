from draw import *


def fig():
    p = Page("S89", 177)
    root = D.parent / "clinical28/public"
    w = pd.read_table(root / "Clinical28_budget.tsv")
    d = pd.read_table(root / "Clinical28_sampling.tsv")
    for start, (table, scope, title, two) in enumerate(
        [
            (w, "Remission", "Remission", True),
            (w, "All", "Full cohort", True),
            (d, "Remission", "Remission", False),
        ]
    ):
        yy = 59 * start
        v = table.query('scope==@scope and group!="Multiple biopsies"')
        data = v.query(
            "score=='Two' and comparator=='One'" if two else "score=='Peak' and comparator=='One'"
        )
        letters = "ABCDEFGHI"[3 * start :]
        a = p.panel(
            letters[0],
            (0, yy, 64, 59),
            title + " (" + str(data.people.iloc[0]) + ")",
            (14, 16, 5, 12),
        )
        for i, row in enumerate(data.itertuples()):
            y = np.array([row.blood, row.one, row.two if two else row.peak])
            a.plot(i + np.array([-0.19, 0, 0.19]), y, color="k", lw=0.8)
            a.scatter(
                i + np.array([-0.19, 0, 0.19]),
                y,
                c=[PURPLE, TEAL, RED],
                edgecolor="white",
                lw=0.5,
                s=25,
                zorder=4,
            )
        a.set(
            xticks=range(3),
            xticklabels=["IBD", "UC", "CD"],
            ylim=(0.43, 1.02),
            yticks=[0.5, 0.7, 0.9],
            xlim=(-0.45, 2.45),
            ylabel="AUROC",
        )
        a.axhline(0.5, color="k", lw=0.6, ls=":")
        key(a, ["Blood", "One", "Two" if two else "Peak"], [PURPLE, TEAL, RED])
        for j, comp in enumerate(["One", "Blood"]):
            a = p.panel(
                letters[1 + j],
                (64 + 59.5 * j, yy, 59.5, 59),
                (["Two vs one", "Two vs blood"] if two else ["Peak vs one", "One vs blood"])[j],
                (10, 11, 18, 13),
            )
            g = v[v.comparator == comp]
            if not two and j:
                g = g[g.score == "One"]
            stem(a)
            forest(a, g, [RED, BLUE][j], what="difference")
            for i, r in enumerate(g.itertuples()):
                a.text(
                    1.05,
                    i,
                    "<0.001" if r.q < 0.001 else "%.3f" % r.q,
                    va="center",
                    transform=a.get_yaxis_transform(),
                )
            a.text(1.05, 1.015, "q", ha="left", va="bottom", transform=a.transAxes)
            a.set(
                ylim=(2.55, -0.55),
                yticks=range(3),
                yticklabels=["IBD", "UC", "CD"],
                xlabel="ΔAUROC",
            )
            if j:
                a.set(xlim=(-0.14, 0.66), xticks=[0, 0.3, 0.6])
            else:
                a.set(xlim=(-0.025, 0.245), xticks=[0, 0.1, 0.2])
            a.axvline(0, color="k", ls=":", lw=0.65)
    save(p)


if __name__ == "__main__":
    fig()
