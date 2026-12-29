from response import *
from himofig import *
import qa_pdf
from matplotlib.lines import Line2D
from matplotlib.colors import LinearSegmentedColormap

C = [LINE[k] for k in ["MonoMac", "T", "Fibroblast", "Epithelial"]] + ["#cad5dd"]
order = [5, 3, 1, 2, 4, 0, 6]
names = [NM[k] for k in order]
lab = ["Core", "Epi", "Mixed", "Other", "Stroma", "Myeloid", "T cell"]
cols = [RED, "#f6ac72", "#efdbb3", "#cbd6e1", TEAL, BLUE, PURPLE]
tissues = ["Colon", "Kidney"]
orgcol = [BLUE, PURPLE]
p = Page("S47", 246)


def tab(k):
    return pd.read_table(U / (k + ".tsv"))


def txt(x, y, label, ha="left", **kw):
    p.fig.text(x / 183, 1 - y / 246, label, size=9, va="center", ha=ha, **kw)


def mark(x, y, color, label):
    p.fig.add_artist(
        Line2D(
            [x / 183], [1 - y / 246], lw=0, marker="o", ms=6, c=color, transform=p.fig.transFigure
        )
    )
    txt(x + 2.4, y, label)


def axs(a):
    a.spines["left"].set_visible(False)
    a.tick_params(axis="y", length=0, pad=2)


def forest(a, y, r, col, flag=True):
    a.hlines(y, r.lo, r.hi, color=col, lw=1.2)
    a.scatter(
        r.effect, y, s=15, ec=col, lw=0.95, fc=col if not flag or r.q < 0.05 else "white", zorder=4
    )


def refer(a):
    axs(a)
    a.axvline(0, color="#517a99", ls=":", lw=0.75, zorder=0)


def stars(q):
    return "***" if q < 0.001 else "**" if q < 0.01 else "*" if q < 0.05 else ""


def horizontal(a, mat, clrs, labels, xt="Neighbors (%)"):
    base = 0
    for v, col in zip(mat.T, clrs):
        a.barh(range(len(v)), v, left=base, height=0.78, color=col, ec="white", lw=0.25)
        base += v
    a.set(
        yticks=range(len(labels)),
        yticklabels=labels,
        ylim=(len(labels) - 0.4, -0.6),
        xlim=(0, 100),
        xticks=[0, 50, 100],
        xlabel=xt,
    )
    axs(a)


def composition():
    for j, t in enumerate(tissues):
        d = tab("Niche_composition").query("organ == @t").set_index("niche").loc[names]
        a = p.panel(
            "AB"[j],
            (j * 60, 0, 60, 60),
            ["Colon neighborhoods", "Kidney projection"][j],
            (14.7, 14, 4.6, 11.5),
        )
        horizontal(a, d[["Myeloid", "T", "Fibroblast", "Epithelial", "Other"]].values * 100, C, lab)
    for x, c, label in zip(
        [3, 22, 40, 70, 98], C, ["Myeloid", "T cell", "Fibroblast", "Epithelium", "Other"]
    ):
        mark(x, 9.8, c, label)
    a = p.panel("C", (120, 0, 63, 60), "Niche frequencies", (16, 9, 5, 11.5))
    d = tab("Niche_fractions").pivot(index="dx", columns="niche", values="percent")
    horizontal(
        a,
        d.loc[["HC", "CD", "UC", "Ctrl", "LN"], names].values,
        cols,
        ["HC", "CD", "UC", "Ctrl", "LN"],
        "Centers (%)",
    )
    a.axhline(2.5, c="black", lw=0.6)


def maps():
    d = read("maps")
    for j, t in enumerate(tissues):
        r = d[d["case"] & (d.organ == t)].nlargest(1, "focus").iloc[0]
        o = np.load(T / f"sp_{r.j:02d}.npz")
        ix = o["field"] == r.fid
        xy = o["xy"][ix]
        cl = np.load(T / f"predict{r.j}.npy")[ix]
        w = 58
        h = 43
        grid = (
            np.array(np.meshgrid(*[np.linspace(x.min(), x.max(), 40) for x in xy.T]))
            .reshape(2, -1)
            .T
        )
        radius = np.median(cKDTree(xy).query(xy, k=25)[0][:, -1])
        half = min(6.9 * radius, *(np.ptp(xy, axis=0) * [0.5, 0.5 * w / h]))
        bb = np.array([half, half * h / w])
        grid = grid[((grid >= xy.min(0) + bb) & (grid <= xy.max(0) - bb)).all(1)]
        if not len(grid):
            grid = (xy.min(0) + xy.max(0))[None, :] / 2
        score = np.array(
            [
                cKDTree(xy[cl == k] / bb).query_ball_point(
                    grid / bb, 1, p=np.inf, return_length=True
                )
                for k in [0, 6, 4]
            ]
        )
        center = grid[np.argmax(score.min(0))]
        cut = (np.abs(xy - center) < bb).all(1)
        a = p.panel(
            "DE"[j], (60 * j, 60, 60, 62), ["Crohn disease", "Lupus nephritis"][j], (1, 7, 1, 12)
        )
        a.set(
            xlim=[center[0] - half, center[0] + half], ylim=[center[1] + bb[1], center[1] - bb[1]]
        )
        a.axis("off")
        a.set_aspect("equal")
        for n, col in zip(order, cols):
            a.scatter(*xy[cut & (cl == n)].T, c=col, ec="white", lw=0.13, s=7.3)
        np.savez(T / (t + "_view.npz"), xy=xy[cut], niche=cl[cut], center=center, unit=radius)
    for x, y, c, k in zip([4, 24, 41, 65, 4, 34, 68], [114] * 4 + [119] * 3, cols, lab):
        mark(x, y, c, k)
    a = p.panel("F", (120, 60, 63, 62), "Disease minus reference", (15.5, 14, 3.5, 12))
    d = tab("Niche_case_shifts")
    refer(a)
    for j, t in enumerate(tissues):
        mark([126, 151][j], 70, orgcol[j], t)
        for n, r in enumerate(d[d.organ.eq(t)].set_index("niche").loc[names].itertuples()):
            forest(a, n - 0.17 + 0.34 * j, r, orgcol[j])
    a.set(
        yticks=range(7),
        yticklabels=lab,
        ylim=(6.6, -0.6),
        xlim=(-42, 45),
        xticks=[-40, -20, 0, 20, 40],
        xlabel="Difference (pp)",
    )


def contrasts():
    d = tab("Niche_response")
    a = p.panel("G", (0, 122, 63, 61), "T vs myeloid niches", (17.6, 15, 5, 12))
    refer(a)
    for j, t in enumerate(tissues):
        mark([5, 27][j], 132, orgcol[j], t)
        do = d[
            (d.organ == t) & (d.anchor == "Fibroblast") & (d.contrast == "T vs myeloid")
        ].set_index("program")
        for n, r in enumerate(
            do.loc[["Homing", "CXCL", "IFN", "ECM", "Remodel", "Contract", "Early"]].itertuples()
        ):
            forest(a, n - 0.17 + 0.34 * j, r, orgcol[j])
    a.set(
        yticks=range(7),
        yticklabels=["Homing", "CXCL9/10", "IFN", "ECM", "MMP", "Actin", "Early"],
        ylim=(6.7, -0.7),
        xlim=(-0.44, 0.57),
        xticks=[-0.4, 0, 0.4],
        xlabel="Fibroblast shift (SD)",
    )
    a = p.panel("H", (63, 122, 58, 61), "Renal fibroblasts", (12.5, 11, 4, 13))
    a.axhline(0, color="#658399", lw=0.72, ls=":")
    u = read("responses").query(
        "organ=='Kidney' and case and contrast=='T vs myeloid' and anchor=='Fibroblast'"
    )
    v = u.pivot(index="unit", columns="program", values="delta")[["Homing", "Remodel"]].dropna()
    for r in v.values:
        a.plot([0, 1], r, lw=0.65, c="#98b2c9")
    for n, c in enumerate([PURPLE, TEAL]):
        a.scatter(np.repeat(n, len(v)), v.iloc[:, n], s=12, c=c, ec="white", lw=0.32, zorder=3)
        a.scatter(n, v.iloc[:, n].mean(), s=24, c="black", marker="D", zorder=4)
    a.set(
        xlim=(-0.4, 1.4),
        xticks=[0, 1],
        xticklabels=["Homing", "MMP"],
        ylabel="T minus myeloid (SD)",
    )
    for n in range(2):
        r = d[
            d.organ.eq("Kidney")
            & d.program.eq(v.columns[n])
            & (d.contrast == "T vs myeloid")
            & (d.anchor == "Fibroblast")
        ].iloc[0]
        txt(85.1 + n * 23.1, 131.3, "q = %.3f" % r.q, "center")
    a = p.panel("I", (121, 122, 62, 61), "Myeloid vs stroma", (17, 10.5, 4, 12))
    refer(a)
    for n, (cell, g) in enumerate(
        [
            ("Epithelial", "IFN"),
            ("Fibroblast", "IFN"),
            ("Fibroblast", "ECM"),
            ("Fibroblast", "Homing"),
            ("Myeloid", "S100"),
            ("Myeloid", "C1Q"),
        ]
    ):
        r = d[
            d.organ.eq("Kidney")
            & d.program.eq(g)
            & (d.contrast == "Myeloid vs stroma")
            & (d.anchor == cell)
        ].iloc[0]
        forest(a, n, r, PURPLE)
        a.text(r.hi + 0.018, n + 0.18, stars(r.q), ha="left", va="center", weight="bold")
    for y in [0.5, 3.5]:
        a.axhline(y, lw=0.5, c="#a6bdcf")
    a.set(
        yticks=range(6),
        yticklabels=["Epi IFN", "Fib IFN", "Fib ECM", "Homing", "M S100", "M C1Q"],
        ylim=(5.55, -0.55),
        xlim=(-0.21, 0.5),
        xticks=[-0.2, 0, 0.2, 0.4],
        xlabel="Kidney shift (SD)",
    )


def continuous():
    a = p.panel("J", (0, 183, 61, 63), "T cell fraction and RNA", (18, 15, 3, 12))
    d = tab("Niche_continuous")
    refer(a)
    for j, t in enumerate(tissues):
        mark([4, 28][j], 193, orgcol[j], t)
        for i, (anchor, g) in enumerate(
            [
                ("Myeloid", "CXCL"),
                ("Myeloid", "S100"),
                ("Myeloid", "C1Q"),
                ("Fibroblast", "CXCL"),
                ("Fibroblast", "Homing"),
                ("Fibroblast", "Remodel"),
            ]
        ):
            r = d[d.organ.eq(t) & d.anchor.eq(anchor) & d.program.eq(g)].iloc[0]
            forest(a, i - 0.17 + j * 0.34, r, orgcol[j])
    a.axhline(2.5, lw=0.5, c="#a6bdcf")
    a.set(
        yticks=range(6),
        yticklabels=["M CXCL", "M S100", "M C1Q", "Fib CXCL", "Homing", "MMP"],
        ylim=(5.55, -0.6),
        xlim=(-0.1, 0.09),
        xticks=[-0.08, 0, 0.08],
        xlabel="Partial r (Fisher z)",
    )
    a = p.panel("K", (61, 183, 65, 63), "CXCL9/10 by source", (21.5, 10, 4, 12))
    d = tab("Crossplatform_sites")
    d = d[d.anchor.eq("Myeloid") & d.program.eq("CXCL")].copy()
    refer(a)
    for j, r in enumerate(d.itertuples()):
        forest(a, j, r, [BLUE, PURPLE][j] if j < 2 else TEAL, False)
    a.axhline(1.5, lw=0.66, c="#a6bdcf")
    a.set(
        yticks=range(7),
        yticklabels=[g + "  " + str(n) for g, n in zip(d.src, d.n)],
        ylim=(6.6, -0.6),
        xlim=(-0.09, 0.145),
        xticks=[-0.05, 0, 0.05, 0.1],
        xlabel="Partial r (Fisher z)",
    )
    a = p.panel("L", (126, 183, 57, 63), "Across seven sources", (14, 12, 3, 12))
    d = tab("Crossplatform_summary")
    d = d[d.anchor.eq("Myeloid")].set_index("program")
    refer(a)
    for j, g in enumerate(["CXCL", "C1Q", "S100", "IFN"]):
        r = d.loc[g]
        forest(a, j, r, BLUE)
        if r.q < 0.05:
            a.text(-0.012, j - 0.43, "q = %.3f" % r.q, ha="right", va="center")
    a.set(
        yticks=range(4),
        yticklabels=["CXCL", "C1Q", "S100", "IFN"],
        ylim=(3.45, -0.94),
        xlim=(-0.176, 0.067),
        xticks=[-0.15, -0.075, 0, 0.05],
        xlabel="Mean Fisher z",
    )


composition()
maps()
contrasts()
continuous()
p.save()
issues, docs, img = qa_pdf.audit("S47", p.dir.parent)
print(issues[:12])
for name, r in [("issues", issues), ("files", docs), ("image", img)]:
    pd.DataFrame(r).to_csv(D / (name + ".tsv"), sep="\t", index=False)
