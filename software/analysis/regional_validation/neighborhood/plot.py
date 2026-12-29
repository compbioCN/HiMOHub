from test import *
from himofig import *
from matplotlib.lines import Line2D
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from matplotlib.patches import Rectangle
from matplotlib.transforms import blended_transform_factory
import qa_pdf


def tab(n):
    return pd.read_table(U / (n + ".tsv"))


def stars(q):
    return "***" if q < 0.001 else "**" if q < 0.01 else "*" if q < 0.05 else ""


def text(x, y, label, ha="left", **kwargs):
    p.fig.text(x / 183, 1 - y / p.h, label, ha=ha, va="center", size=9, **kwargs)


def icon(x, y, col, txt):
    p.fig.add_artist(
        Line2D(
            [x / 183], [1 - y / p.h], marker="o", ms=6.5, lw=0, c=col, transform=p.fig.transFigure
        )
    )
    text(x + 2.55, y, txt)


def forest(a, y, r, c):
    a.plot([r.lo, r.hi], [y, y], c=c, lw=1.18)
    a.scatter(
        r.effect,
        y,
        marker="o",
        s=19,
        edgecolor=c,
        lw=1,
        facecolor=c if r.q < 0.05 else "white",
        zorder=4,
    )


def qtxt(q):
    return "<0.001" if q < 0.001 else f"{q:.3f}"


def axes(a):
    a.axvline(0, ls=":", lw=0.92, c="#7492A5", zorder=0)
    a.spines["left"].set_visible(False)
    a.tick_params(axis="y", length=0)


def cbar(img, x, y, w, v):
    ca = p.sub((x, y, w, 2.5))
    cb = p.fig.colorbar(img, cax=ca, orientation="horizontal", ticks=[-v, 0, v], format="%g")
    cb.outline.set_linewidth(0.4)
    ca.tick_params(pad=0.8, length=1.5)


p = Page("F5", 246)
C = [LINE[k] for k in ["MonoMac", "T", "Epithelial", "Fibroblast"]]
C2 = LinearSegmentedColormap.from_list("soft", [BLUE, "#C3DEF0", "#FFFFFF", "#FACC9E", RED])
OC = [BLUE, PURPLE]


def maps():
    # Choose by interface density only.
    m = read("maps")
    for j, org in enumerate(["Colon", "Kidney"]):
        r = m[m.organ == org].nlargest(1, "centers").iloc[0]
        o = dict(np.load(I / ("map" + r.unit + ".npz")))
        ix = o["field"] == r.field
        xy = o["xy"][ix]
        c = o["c"][ix]
        u = o["subtype"][ix]
        bb = o["B"][ix]
        sel = (c == 0) & (bb[:, 2:] > 0).all(axis=1) & o["ok"][ix]
        near = cKDTree(xy)
        rad = np.median(near.query(xy, k=25)[0][:, -1])
        # Densest myeloid interface within the selected biopsy/field.
        grid = (
            np.array(np.meshgrid(*[np.linspace(x.min(), x.max(), 43) for x in xy.T]))
            .reshape(2, -1)
            .T
        )
        half = 6.1 * rad
        h = half * 43 / 58
        v = xy[sel] / [half, h]
        vmn = cKDTree(v).query_ball_point(grid / [half, h], 1, p=np.inf, return_length=True)
        center = grid[np.argmax(vmn)]
        center = np.clip(center, xy.min(0) + [half, h], xy.max(0) - [half, h])
        keep = (np.abs(xy - center) < [half, h]).all(axis=1)
        a = p.panel(
            "AB"[j],
            (j * 60, 0, 60, 61),
            ["Colon, ulcerative colitis", "Kidney, lupus nephritis"][j],
            (1, 7, 1, 10),
        )
        a.set(xlim=(center[0] - half, center[0] + half), ylim=(center[1] + h, center[1] - h))
        a.set_aspect("equal")
        a.axis("off")
        for i in [-1, 2, 3, 0, 1]:
            match = keep & (c == i)
            z = xy[match]
            a.scatter(
                *z.T,
                s=7.8 if i >= 0 else 4.8,
                edgecolor="white",
                lw=0.19,
                c=C[i] if i >= 0 else "#DFE6EE",
                rasterized=False,
            )
        # Mark T-bearing myeloid cells at epithelial/fibroblast interfaces.
        cut = keep & sel & (bb[:, 1] > 0)
        a.scatter(*xy[cut].T, s=8.2, ec="#173F63", lw=0.45, fc="none")
        np.savez_compressed(
            I / ("window" + org + ".npz"),
            xy=xy,
            center=center,
            half=half,
            h=h,
            selected=keep,
            highlight=cut,
            c=c,
            subtype=u,
        )
    icon(3, 54, C[0], "Myeloid")
    icon(27, 54, C[1], "T cell")
    icon(3, 58.5, C[2], "Epithelium")
    icon(27, 58.5, C[3], "Fibroblast")
    icon(64, 54, C[0], "Myeloid cell near a T cell")
    text(66.5, 58.5, "at a stromal interface")
    p.fig.add_artist(
        Line2D(
            [64 / 183],
            [1 - 54 / p.h],
            marker="o",
            ms=6.5,
            lw=0,
            mew=0.86,
            mec="#173F63",
            mfc=C[0],
            transform=p.fig.transFigure,
        )
    )
    a = p.panel("C", (120, 0, 63, 61), "Kidney myeloid subsets", (17, 9.5, 14.5, 12.5))
    x = tab("Subtype").query("organ=='Kidney'").set_index("subtype")
    axes(a)
    order = ["MAC", "MDC", "Mono", "cDC", "pDC", "cycMNP"]
    a.set(
        ylim=(5.6, -1.3),
        xlim=(-7.15, 4.8),
        yticks=range(6),
        yticklabels=["Mac.", "MDC", "Mono.", "cDC", "pDC", "Cycling"],
        xticks=[-6, -3, 0, 3],
        xlabel="Difference (pp)",
    )
    tr = blended_transform_factory(a.transAxes, a.transData)
    a.text(1.21, -0.94, "q", ha="center", va="center", transform=tr, weight="bold")
    for j, k in enumerate(order):
        r = x.loc[k]
        forest(a, j, r, PURPLE)
        a.text(
            1.21,
            j,
            qtxt(r.q),
            ha="center",
            va="center",
            transform=tr,
            weight="bold" if r.q < 0.05 else "normal",
        )


def heat():
    names = ["CXCL", "C1Q", "S100", "Inflammatory", "IFN"]
    tab0 = tab("Crosscell")
    for j, org in enumerate(["Colon", "Kidney"]):
        a = p.panel("DE"[j], (j * 61, 61, 61, 60), org + " fibroblasts", (17, 8, 3, 17.5))
        b = tab0[(tab0.organ == org) & tab0.partner.eq("Fibroblast")]
        rows = ["IFN", "Homing", "ECM", "Remodel", "Early", "Contract"]
        score = b.pivot(index="program", columns="state", values="effect").loc[rows, names[:4]]
        qq = b.pivot(index="program", columns="state", values="q").loc[rows, names[:4]]
        img = a.imshow(
            score, cmap=C2, aspect="auto", vmin=-0.07, vmax=0.07, interpolation="nearest"
        )
        for r, u in zip(*np.where(qq.values < 0.05)):
            a.text(u, r + 0.16, stars(qq.values[r, u]), ha="center", va="center", weight="bold")
        a.set(
            yticks=range(6),
            yticklabels=["IFN", "Homing", "ECM", "MMP", "Early", "Actin"],
            xticks=range(4),
            xticklabels=["9/10", "C1Q", "S100", "IL1"],
        )
        a.tick_params(length=0, pad=1.7)
        for spn in a.spines.values():
            spn.set_visible(False)
        for x in [0.5, 1.5, 2.5]:
            a.axvline(x, lw=0.8, c="white")
        for y in [0.5, 1.5, 2.5, 3.5, 4.5]:
            a.axhline(y, lw=0.8, c="white")
        text(j * 61 + 2, 112.5, "Partial r")
        cbar(img, j * 61 + 20, 111, 34, 0.07)
    a = p.panel("F", (122, 61, 61, 60), "Joint immune neighbors", (18, 14, 4, 12))
    axes(a)
    x = tab("Neighbors").query("organ=='Kidney' and added=='Joint'")
    order = ["IFN", "CXCL", "Early", "Remodel"]
    for i, k in enumerate(order):
        for j, (cell, col) in enumerate([("Epithelial", C[2]), ("Fibroblast", C[3])]):
            r = x[(x.anchor == cell) & x.program.eq(k)].iloc[0]
            y = i - 0.165 + j * 0.33
            forest(a, y, r, col)
            a.text(r.hi + 0.01, y + 0.07, stars(r.q), va="center", ha="left", weight="bold")
    a.set(
        ylim=(3.62, -0.63),
        xlim=(-0.04, 0.255),
        xticks=[0, 0.1, 0.2],
        yticks=range(4),
        yticklabels=["IFN", "CXCL9/10", "Early", "MMP"],
        xlabel="Kidney shift (SD)",
    )
    icon(125, 71, "#E05F48", "Tubules")
    icon(150, 71, C[3], "Fibroblasts")


def linked():
    a = p.panel("G", (0, 121, 77, 65), "CXCL9/10 and adjacent RNA", (23, 16, 5, 12))
    axes(a)
    t = tab("Shared").query("state=='CXCL'").pivot(index="src", columns="program", values="effect")
    order = ["Kidney", "Colon", "Synovium", "Gland", "Lung", "Skin I", "Skin II"]
    a.set(
        ylim=(6.6, -0.6),
        xlim=(-0.051, 0.061),
        xticks=[-0.04, 0, 0.04],
        yticks=range(7),
        yticklabels=["Kidney", "Colon", "Synovium", "Gland", "Lung", "Skin I", "Skin II"],
        xlabel="Partial r",
    )
    for x, c, t0 in [(3, RED, "OAS3 / ICAM1"), (35, TEAL, "ECM"), (53, BLUE, "Early")]:
        icon(x, 132, c, t0)
    for i, k in enumerate(order):
        data = t.loc[k, ["IFN", "ECM", "Early"]].values
        a.plot([min(data), max(data)], [i, i], lw=0.75, c="#8EA8BE")
        a.scatter(
            data, [i - 0.11, i, i + 0.11], c=[RED, TEAL, BLUE], s=22, ec="white", lw=0.4, zorder=3
        )
    a = p.panel("H", (77, 121, 52, 65), "Neighbor preference", (13, 16, 4, 12))
    axes(a)
    a.set(
        xlim=(-0.025, 0.084),
        xticks=[0, 0.03, 0.06],
        ylim=(2.38, -0.64),
        yticks=[0, 1, 2],
        yticklabels=["ECM", "Early", "MMP"],
        xlabel="Fisher z difference",
    )
    x = tab("Shared_contrast").query("state=='CXCL'").set_index("contrast")
    text(103, 132, "OAS3 / ICAM1 minus", ha="center")
    for i, k in enumerate(["ECM", "Early", "Remodel"]):
        t = x.loc[k + " vs IFN"].copy()
        t["lo"], t["hi"], t["effect"] = -t.hi, -t.lo, -t.effect
        forest(a, i, t, RED)
        a.text(
            0.97,
            i - 0.28,
            "q = " + qtxt(t.q),
            transform=blended_transform_factory(a.transAxes, a.transData),
            ha="right",
            va="center",
        )
    a = p.panel("I", (129, 121, 54, 65), "S100 and matrix", (17, 16, 4, 12))
    axes(a)
    a.set(
        ylim=(6.6, -0.6),
        xlim=(-0.09, 0.155),
        xticks=[-0.05, 0.0, 0.10],
        xticklabels=["−0.05", "0", "0.10"],
        yticks=range(7),
        yticklabels=["Kidney", "Colon", "Synovium", "Gland", "Lung", "Skin I", "Skin II"],
        xlabel="Partial r",
    )
    text(156, 132, "CD14 / LYZ / S100A9 / VCAN", ha="center")
    x = tab("Shared").query("state=='S100' and program=='ECM'").set_index("src")
    for i, k in enumerate(order):
        r = x.loc[k]
        forest(a, i, r, TEAL)
        a.text(r.hi + 0.006, i + 0.085, stars(r.q), ha="left", va="center", weight="bold")


def skin():
    x = read("pooled")
    x = (
        x[x.src.str.contains("Skin")]
        .pivot(index=["src", "donor", "ring", "state", "program"], columns="group", values="fisher")
        .reset_index()
    )
    stats0 = tab("Skin_paired")
    for j, (m, k, tit) in enumerate(
        [("C1Q", "Remodel", "C1Q and MMP"), ("S100", "IFN", "S100 and IFN")]
    ):
        t = x.query("ring=='First' and state==@m and program==@k").dropna(
            subset=["reference", "lesion"]
        )
        a = p.panel("JK"[j], (j * 56, 186, 56, 60), tit, (15, 14, 7, 10))
        a.axhline(0, ls=":", lw=0.8, c="#6788A6")
        for r in t.itertuples():
            co = [TEAL, RED][int(r.src == "Skin II")]
            a.plot([0, 1], [r.reference, r.lesion], "-o", c=co, lw=0.78, alpha=0.8, ms=3.15)
        a.plot([0, 1], [t.reference.mean(), t.lesion.mean()], "-o", lw=1.5, c="black", ms=4.6)
        a.set(
            xticks=[0, 1],
            xticklabels=["Nonlesion", "Lesion"],
            xlim=(-0.22, 1.22),
            ylabel="Fisher z",
        )
        q = stats0.query("ring=='First' and state==@m and program==@k").iloc[0].q
        text(29 + 56 * j, 196.6, "n = " + str(len(t)) + "    q = " + qtxt(q), "center")
    a = p.panel("L", (112, 186, 71, 60), "Lesion minus nonlesion", (24, 14, 3, 12))
    icon(119, 196.6, TEAL, "Skin I")
    icon(137, 196.6, RED, "Skin II")
    icon(157, 196.6, PURPLE, "Paired")
    axes(a)
    order = [("C1Q", "Remodel"), ("S100", "IFN"), ("S100", "ECM")]
    a.set(
        ylim=(2.52, -0.47),
        xlim=(-0.09, 0.2),
        xticks=[-0.05, 0, 0.05, 0.1, 0.15],
        yticks=range(3),
        yticklabels=["C1Q–MMP", "S100–IFN", "S100–ECM"],
        xlabel="Fisher z difference",
    )
    for j, (m, k) in enumerate(order):
        g = x.query("ring=='First' and state==@m and program==@k").dropna(
            subset=["reference", "lesion"]
        )
        for idx, src in enumerate(["Skin I", "Skin II", "Paired"]):
            v = g if src == "Paired" else g[g.src.eq(src)]
            d = (v.lesion - v.reference).values
            b, c = stats.t.interval(0.95, len(d) - 1, loc=d.mean(), scale=stats.sem(d))
            y = j + (idx - 1) * 0.25
            co = [TEAL, RED, PURPLE][idx]
            a.plot([b, c], [y, y], c=co)
            a.scatter(d.mean(), y, c=co, s=18, edgecolor="white", lw=0.28, zorder=3)
            if idx == 2:
                q = stats0.query("ring=='First' and state==@m and program==@k").iloc[0].q
                a.text(c + 0.014, y + 0.055, stars(q), ha="left", va="center", weight="bold")


maps()
heat()
linked()
skin()
p.save()
issues, docs, images = qa_pdf.audit("F5", p.dir.parent)
for nm, rows in [("issues", issues), ("docs", docs), ("images", images)]:
    pd.DataFrame(rows).to_csv(D / (nm + ".tsv"), index=False, sep="\t")
print("QA", len(issues), issues[:10])
