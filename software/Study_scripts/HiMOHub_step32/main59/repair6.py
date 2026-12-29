"""Re-export only the two plates with cropped data. Leave upstream scripts and data untouched."""

from paths59 import *
import sys, shutil
import pymupdf as pdf

key = "6"
assert key in ("6", "7")
sys.path[:0] = list(map(str, [S, V] if key == "6" else [B, W]))
import himofig, qa_pdf

himofig.HERE = H


def emit(page):
    page.name = "Fig" + key
    page.dir = H / "output" / page.name
    page.save()
    f = page.dir / (page.name + ".pdf")
    errs, checks, _ = qa_pdf.audit(page.name, H / "output")
    print(errs[:8], checks[0])
    shutil.copyfile(f, H / f.name)
    with pdf.open(f) as d:
        assert len(d) == 1
        fonts = [x[3] for x in d[0].get_fonts()]
        print(fonts)
        assert all("Arial" in ft for ft in fonts)
        d[0].get_pixmap(matrix=pdf.Matrix(1.85, 1.85)).save(H / (page.name + ".png"))


from draw import *
from matplotlib.patches import Rectangle
from scipy.spatial import cKDTree


def f88():
    p = Page("S88", 237)
    xx = pd.read_pickle(Q / "map.pkl")
    source = ["Skin I", "Skin II", "Synovium", "Lung", "Gland", "Brain"]
    # The largest eligible lesion of each skin project is displayed, irrespective of its activity scores.
    ex = []
    sel = []
    for i, k in enumerate(source[:2]):
        r, xy, s, v, h = max(
            [x for x in xx if x[0][0] == k and x[0][3] == "lesion"], key=lambda x: len(x[1])
        )
        ex.append([k, r[1], r[-1], len(xy)])
        for j, (title, col) in enumerate([("IFN", 5), ("S100 / Comp.", 1), ("Early stress", 0)]):
            a = p.panel(
                "ABCDEF"[3 * i + j],
                (61 * j, i * 51, 61, 51),
                title + "   " + ("Skin I" if not i else "Skin II"),
                (1, 8, 1, 1),
            )
            v0 = (v[:, col] + v[:, col + 6]) * 0.5
            pwidth = min(59 / np.ptp(xy[:, 0]), 42 / np.ptp(xy[:, 1])) * 72 / 25.4
            a.scatter(
                *xy.T, c=v0, s=0.8 * pwidth**2, cmap=cm, vmin=-1.5, vmax=1.5, lw=0, marker="h"
            )
            a.set_aspect("equal", "box")
            a.margins(0.025)
            a.invert_yaxis()
            a.axis("off")
            if i == 0 and j == 0:
                bar(p, 36, 1, 20, cm, 1.5, "z")
    r = tab("spatial")
    a = p.panel("G", (0, 102, 79, 76), "Adjacent spots", (25, 12, 5, 22))
    h = r[r.test == "within_Adjacent"]
    g = h.pivot(index="axis", columns="source", values="mean").loc[axis, source]
    a.pcolormesh(g, cmap=cm, vmin=-0.08, vmax=0.08)
    box(a)
    a.set_yticks(np.arange(6) + 0.5, short)
    a.invert_yaxis()
    a.set_xticks(np.arange(6) + 0.5, source, rotation=46, ha="right")
    q = h.pivot(index="axis", columns="source", values="q").loc[axis, source].values
    y, x = np.where(q < 0.05)
    a.scatter(x + 0.5, y + 0.5, c="k", ec="white", lw=0.5, s=15)
    bar(p, 47, 103, 23, cm, 0.08, "r")
    a = p.panel("H", (79, 102, 104, 76), "Near versus distant spots", (26, 17, 5, 15))
    for i, n in enumerate(source[:2]):
        h = r.query('source==@n and test=="local"').set_index("axis").loc[axis]
        forest(a, h, [PURPLE, TEAL][i], np.arange(6) + (i - 0.5) * 0.32, what="mean")
    stem(a)
    key(a, ["Skin I (12)", "Skin II (9)"], [PURPLE, TEAL])
    a.axvline(0, ls=":", lw=0.6, c="k")
    a.set(
        ylim=(5.6, -0.6),
        yticks=range(6),
        yticklabels=short,
        xlabel="Difference in spatial r",
        xlim=(-0.028, 0.058),
        xticks=[-0.02, 0, 0.02, 0.04],
    )
    l = tab("lesions").query("source=='Skin' and term=='Adjacent'").set_index("axis")
    raw = pd.read_pickle(Q / "sections.pkl")
    raw = (
        raw[(raw.band == "Adjacent") & raw.state.isin(["lesion", "reference"])]
        .groupby(["source", "subject", "axis", "state"])
        .within.mean()
        .unstack()
    )
    for j, ax in enumerate(["IFN response", "S100 and complement", "Early stress"]):
        a = p.panel(
            "IJK"[j],
            (45 * j, 178, 45, 59),
            {"S100 and complement": "S100 / Comp."}.get(ax, ax),
            (14, 15, 4, 12),
        )
        z = raw.xs(ax, level=2)[["reference", "lesion"]]
        assert len(z) == 21
        for r0 in z.itertuples():
            a.plot(
                [0, 1],
                list(r0[1:]),
                "o-",
                lw=0.55,
                ms=2,
                alpha=0.64,
                c=PURPLE if r0.Index[0] == "Skin I" else TEAL,
            )
        a.plot([0, 1], z.mean(0), "o-", c="k", lw=1.3, ms=3)
        a.set(
            xticks=[0, 1],
            xticklabels=["Ref.", "Lesion"],
            xlim=(-0.25, 1.25),
            ylim=(-0.1, 0.313),
            yticks=[-0.1, 0, 0.1, 0.2, 0.3],
        )
        if not j:
            a.set_ylabel("Spatial r")
        caption(a, qlab(l.loc[ax, "q"]))
    a = p.panel("L", (135, 178, 48, 59), "IFN contrast", (13, 14, 3, 11))
    g = (
        tab("spatial_pair")
        .query("source=='Both' and (axis=='IFN response' or comparator=='IFN response')")
        .set_index("axis")
    )
    b = g.loc["Early stress"]
    c = g.loc["IFN response"].set_index("comparator").loc["S100 and complement"]
    for i, (v, sign) in enumerate([(b, -1), (c, 1)]):
        a.plot([i] * 2, sign * np.array([v.lo, v.hi]), c=BLUE, lw=1.2)
        a.plot(i, sign * v.beta, "o", c=BLUE, ms=4)
        a.text(i, 0.095, f"{v.q:.3f}", ha="center")
    a.axhline(0, c="k", ls=":", lw=0.6)
    a.set(
        xticks=[0, 1],
        xticklabels=["Early", "S100"],
        xlim=(-0.6, 1.6),
        ylim=(-0.02, 0.116),
        yticks=[0, 0.05, 0.1],
        ylabel="Difference in Δr",
    )
    caption(a, "Adjusted P")
    save(p)


save = emit
f88()
