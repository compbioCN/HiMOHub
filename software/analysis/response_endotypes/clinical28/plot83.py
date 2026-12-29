from plot82 import *


def build():
    p = Page("S83", 238)
    names = ["Marker", "Lineages", "Programs"]
    colors = [RED, BLUE, PURPLE]
    labels = ["S100A8/A9", "+ lineages", "+ programs"]
    fit = tab("weights").query("version=='Full' and model=='Programs' and variable!='Intercept'")
    a = p.panel("A", (0, 0, 75, 61), "IBDome model", (32, 15, 5, 13))
    top(a, "275 biopsies, 190 patients")
    a.axvline(0, lw=0.65, color="black")
    a.barh(range(7), fit.beta * 100, color=[RED] + 4 * [BLUE] + 2 * [PURPLE], height=0.65)
    a.set(
        yticks=range(7),
        yticklabels=[
            "S100A8/A9",
            "Phagocytes",
            "T cells",
            "Stroma",
            "Epithelium",
            "S100 response",
            "Epithelial stress",
        ],
        ylim=(6.65, -0.65),
        xticks=[-2, 0, 2, 4, 6],
        xlim=(-2.3, 7.3),
        xlabel="Weight (×100)",
    )
    no(a)
    for j, scope in enumerate(["All", "Remission"]):
        a = p.panel("BC"[j], (75 + 54 * j, 0, 54, 61), ["MSCCR", "Remission"][j], (12, 15, 5, 13))
        d = tab("roc").query("version=='Full' and family=='Primary' and scope==@scope")
        top(a, ["543 patients", "147 patients"][j])
        a.plot([0, 1], [0, 1], c="black", lw=0.7, ls=":")
        for lab, l, c in zip(names, labels, colors):
            r = d[d.model == lab]
            a.plot(r.fpr, r.tpr, color=c, label=l)
        a.set(
            xlim=(-0.025, 1.025),
            ylim=(-0.025, 1.025),
            xticks=[0, 0.5, 1],
            yticks=[0, 0.5, 1],
            xlabel="False positive rate",
            ylabel="True positive rate",
        )
        a.legend(
            loc="lower right",
            borderpad=0.06,
            borderaxespad=0.16,
            handletextpad=0.3,
            handlelength=0.9,
            labelspacing=0.15,
        )
    a = p.panel("D", (0, 61, 90, 59), "Histological activity", (28, 16, 4, 13))
    leg(a, ["Marker", "Lineages", "Programs"], colors)
    d = tab("auc").query("version=='Full' and (family=='By diagnosis' or family=='Primary')")
    for j, k in enumerate(["All", "Remission", "UC", "CD"]):
        u = d[d.scope == k].set_index("model")
        for i, (lab, c) in enumerate(zip(names, colors)):
            r = u.loc[lab]
            yi = j + (i - 1) * 0.23
            a.hlines(yi, r.lo, r.hi, color=c, lw=1.1)
            a.plot(r.auc, yi, "o", ms=4, c=c)
    a.set(
        yticks=range(4),
        yticklabels=["All (543)", "Rem. (147)", "UC (185)", "CD (358)"],
        xlim=(0.64, 0.965),
        xticks=[0.7, 0.8, 0.9],
        ylim=(3.53, -0.53),
        xlabel="AUROC",
    )
    no(a)
    a = p.panel("E", (90, 61, 93, 59), "Incremental discrimination", (34, 15, 4, 13))
    d = tab("gain").query("version=='Full' and family=='Primary'")
    leg(a, ["All", "Remission"], [TEAL, PURPLE])
    a.axvline(0, color="black", ls=":", lw=0.7)
    for j, (sc, c) in enumerate([("All", TEAL), ("Remission", PURPLE)]):
        for i, r in enumerate(d[d.scope == sc].itertuples()):
            yi = i + j * 0.34
            a.hlines(yi, r.lo, r.hi, color=c, lw=1.2)
            a.plot(r.gain, yi, "o", ms=4.5, mfc=c if r.q < 0.05 else "white", mec=c)
            if r.q < 0.05:
                a.text(0.005, yi, qstr(r.q), va="center")
    a.set(
        yticks=np.arange(3) + 0.17,
        yticklabels=["L vs M", "P vs M", "P vs L"],
        xlim=(-0.08, 0.055),
        xticks=[-0.06, -0.03, 0, 0.03],
        ylim=(2.8, -0.52),
        xlabel="AUROC difference",
    )
    no(a)
    r, _, b = pd.read_pickle(P / "models.pkl")["Full"]
    g = r[r.nancy.notna()]
    g = g[g.groupby("pid").site.transform("nunique").gt(1)]
    z = b.loc[g.index, ["S100", "Epithelial stress", "S100 response"]]
    z -= z.groupby(g.pid).transform("mean")
    for j, (k, c) in enumerate(
        [("S100 response", LINE["MonoMac"]), ("Epithelial stress", LINE["Epithelial"])]
    ):
        a = p.panel("FG"[j], (61 * j, 120, 61, 59), k, (13, 15, 4, 13))
        a.axhline(0, lw=0.55, c="black", ls=":", zorder=0)
        a.axvline(0, lw=0.55, c="black", ls=":", zorder=0)
        a.scatter(z[k], z.S100, color=c, s=7, lw=0, alpha=0.55)
        a.set(
            xlabel="Local program (s.d.)",
            ylabel="Local S100A8/A9",
            ylim=(-4, 4.4),
            xlim=(-8.55, 8.55),
            xticks=[-8, -4, 0, 4, 8],
            yticks=[-4, -2, 0, 2, 4],
        )
        top(a, "1,089 biopsies, 451 patients")
    a = p.panel("H", (122, 120, 61, 59), "Adjusted slopes", (18, 16, 4, 13))
    leg(a, ["S100", "Stress"], [LINE["MonoMac"], LINE["Epithelial"]])
    u = tab("regional").query("version=='Full' and adjustment=='Histology'")
    labs = ["All", "UC", "CD", "Remission"]
    for j, k in enumerate(labs):
        for i, (t, c) in enumerate(
            [("S100 response", LINE["MonoMac"]), ("Epithelial stress", LINE["Epithelial"])]
        ):
            r = u.query("scope==@k and term==@t").iloc[0]
            yi = j + i * 0.34
            a.hlines(yi, r.lo, r.hi, color=c, lw=1.2)
            a.plot(r.beta, yi, "o", mfc=c if r.q < 0.05 else "white", mec=c, ms=4.5)
    a.axvline(0, color="black", lw=0.65, ls=":", zorder=0)
    a.set(
        yticks=np.arange(4) + 0.17,
        yticklabels=["All", "UC", "CD", "Rem."],
        xlim=(-0.34, 1.3),
        xticks=[0, 0.5, 1],
        xlabel="Within-patient β",
        ylim=(3.7, -0.44),
    )
    no(a)
    a = p.panel("I", (0, 179, 90, 59), "S100 response versus stress", (29, 16, 5, 13))
    v = u[u.term.str.contains("minus")].set_index("scope")
    forest(
        a,
        [v.loc[k] for k in labs],
        ["All (451)", "UC (156)", "CD (295)", "Rem. (124)"],
        "beta",
        (-0.08, 1.3),
        [0, 0.5, 1],
        "Difference in slopes",
        TEAL,
    )
    top(a, "All q < 0.01")
    a = p.panel("J", (90, 179, 93, 59), "Paired regional contrasts", (25, 16, 6, 13))
    v = tab("ranks")
    leg(a, ["Full", "No S100 genes"], [PURPLE, GOLD])
    for j, k in enumerate(labs):
        for i, (lab, c) in enumerate([("Full", PURPLE), ("No S100", GOLD)]):
            r = v.query("scope==@k and version==@lab").iloc[0]
            yi = j + i * 0.36
            a.hlines(yi, r.lo, r.hi, color=c, lw=1.4)
            a.plot(r.difference, yi, "o", mfc=c if r.lo > 0 else "white", mec=c, ms=4.5)
    a.axvline(0, color="black", lw=0.65, ls=":", zorder=0)
    a.set(
        yticks=np.arange(4) + 0.18,
        yticklabels=["All", "UC", "CD", "Remission"],
        xlim=(-0.065, 0.24),
        xticks=[-0.05, 0, 0.05, 0.1, 0.15, 0.2],
        xlabel="Difference in Spearman ρ",
        ylim=(3.8, -0.45),
    )
    no(a)
    save(p)


if __name__ == "__main__":
    build()
