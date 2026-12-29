"""Original vector anatomy. All coordinates in the panel are mm."""

from matplotlib.path import Path as MPath
from matplotlib.patches import PathPatch, Ellipse, Rectangle, Wedge
from fontTools.svgLib.path import parse_path
from fontTools.pens.basePen import BasePen
from himofig import *


class Pen(BasePen):
    def __init__(s):
        super().__init__(None)
        s.v = []
        s.c = []

    def _moveTo(s, p):
        s.v.append(p)
        s.c.append(1)

    def _lineTo(s, p):
        s.v.append(p)
        s.c.append(2)

    def _curveToOne(s, *p):
        s.v.extend(p)
        s.c.extend([4] * 3)

    def _qCurveToOne(s, *p):
        s.v.extend(p)
        s.c.extend([3] * 2)

    def _closePath(s):
        s.v.append(s.v[0])
        s.c.append(79)


def anatomical(a, m):
    a.set(xlim=(0, 88), ylim=(72, 0))
    a.axis("off")

    def line(d, fill="none", edge="#9D6A6B", w=0.33, alpha=1, flip=False):
        pen = Pen()
        parse_path(d, pen)
        v = np.array(pen.v, dtype=float)
        if flip:
            v[:, 0] = 88 - v[:, 0]
        a.add_patch(
            PathPatch(
                MPath(v, pen.c),
                facecolor=fill,
                edgecolor=edge,
                alpha=alpha,
                lw=w,
                capstyle="round",
                joinstyle="round",
            )
        )

    def oval(x, y, w, h, fc, ec="none", angle=0):
        a.add_patch(Ellipse((x, y), w, h, angle=angle, facecolor=fc, edgecolor=ec, lw=0.38))

    for flip in [False, True]:
        line(
            "M44 2 C38 2 38 6 39 10 Q38 9 38.7 12 Q39 13 40 13 L41.8 15 L41.7 18 Q41 19 36 20 C31 20 32.2 27 30 34 C28 37.5 28 40 26.3 44 C24 45 22 47 22.7 47.4 L24.5 46.4 Q21.5 52 23 51 L25.4 48.7 Q24 53 25.5 51.2 Q27.7 49 28.1 45.7 Q32 40 33 36 Q35 32 36.5 27 C38 30 37.8 37 36 41 C33.6 48 37 58 36.7 62 Q35.6 65 36.4 70 L41.8 70 Q42.5 65 42 62 Q43.7 57 43.8 51 L44 50",
            "#F8E6D9",
            "#C69983",
            0.45,
            flip=flip,
        )
        line(
            "M38 21 Q41 21 43.5 22 M36 23 Q35 30 32.1 34 M40 14 Q40.9 17 44 16 M37.5 42 Q41 44 43 48 M37 49 Q38 52 39 59",
            "none",
            "#D4A998",
            0.48,
            flip=flip,
        )
        line("M41 7 Q44 4 44 7 L44 11 Q40 12 40 9Z", "#CEB7DD", "#AE93BF", 0.35, flip=flip)
        for i, j in [(41, 7), (42, 5.8), (43.2, 5.6), (40.9, 8.5), (42.1, 9.2), (43.4, 9.4)]:
            oval(88 - i if flip else i, j, 1.9, 2.2, "#D8C7E7", "#9576A7")
        line(
            "M44 7 Q42 7 42.7 8.7 M43.3 5 Q42 6 43.2 6.5 M40.2 8 Q41 7 41.6 8.8",
            "none",
            "#9471AA",
            0.5,
            flip=flip,
        )
        line(
            "M40.2 12.3 Q41.4 14.3 42.4 14 L41.5 15.2 Q40.4 15 40.2 12.3Z",
            "#F5B76C",
            "#BD7357",
            0.35,
            flip=flip,
        )
        line(
            "M43.7 21.2 C42 20 38 21.4 37.5 28 Q37 32 39 31.2 L43.2 29.6Z",
            "#ECA4A9",
            "#B45D6A",
            0.5,
            flip=flip,
        )
        line("M42.4 22 Q39 22 38.5 28", "none", "#F8CFCA", 1.4, flip=flip)
        line(
            "M44 23 L41 25.6 L40.2 28.5 M41 25.6 L39 26.8 M40.5 27.3 L41.7 28.8 M42.5 24.6 L40.6 23.7",
            "none",
            "#8C6075",
            0.65,
            flip=flip,
        )
        line(
            "M40.7 35 C36.6 34 37.6 41 40 39 Q41.1 38.4 40.1 37.4 Q42.6 36.1 40.7 35Z",
            "#B35865",
            "#8B4655",
            0.38,
            flip=flip,
        )
        line("M40 37.5 C41 37 40.5 41 43.5 46.6", "none", "#D5A852", 0.6, flip=flip)
        line(
            "M43 27 Q40 22 36 23 Q34 31 31.5 35 L27 44 M43 29 L43.5 40 L39 47 L39.6 60",
            "none",
            "#C54E58" if flip else "#6193AE",
            0.8,
            0.78,
            flip=flip,
        )
        line("M41.7 17 V21 M39 54 Q38.5 64 39.4 68", "none", "#F7F4DD", 1.7, flip=flip)
        x = 49 if flip else 39
        oval(x, 62, 3.5, 2.5, "#85BDCB", "#4F8397")
        oval(x, 61.6, 2.2, 0.8, "#D3E7EB")
    line("M43 12 Q44 10 45 12 L44 13Z", "#DDA688")
    line("M42.7 14 Q44 13 45.3 14 Q44 15 42.7 14Z", "#D4777A")
    line("M44 16 V23", "none", "#90B4BF", 2.3)
    for t in np.arange(17, 23, 0.83):
        line(f"M43.3 {t} h1.4", "none", "#486D80", 0.46)
    line("M45 27 Q43 21 46 22.8 Q47 23.1 46.2 25", "none", "#C95753", 1.6)
    line("M43 24 C40 24.7 42.6 29.8 46 30 C48.2 24 45 23.5 44 25Z", "#CD5759", "#87324A", 0.42)
    line("M42.5 25 Q42 27 45.2 29 M44 25 L43 26 L43 27", "none", "#FFBF9B", 0.55)
    line(
        "M45 30 Q45.5 33 47.7 31.1 C51.3 30.2 50.2 36.4 45.6 36 Q43 35.9 43 37 L42 36 Q46 34 44.1 30Z",
        "#E99B88",
        "#B7665F",
        0.44,
    )
    line("M37.6 34.8 C37 29 41 29 46 31 Q44 34.5 37.6 34.8Z", "#A65346", "#793534", 0.4)
    line("M38.5 32 Q39.6 30 42 30.9", "none", "#D57C61", 1.05)
    line("M42 36 Q45 34 48 35.2 Q47 36.2 42 36.5Z", "#F1B64D", "#CD9240")
    for d in [
        "M39 43.6 V38.7 Q39 37.5 41 37.8 L47.5 37.6 Q49 37.6 48.8 39.1 V43 Q48.8 45 46 44.7 Q44 44.9 44 46.2",
        "M41 42 C45 45 51 41 44 41 Q38.8 40.9 42 39.5 Q43 39 47 39.5",
    ]:
        for w, c in [(3.8, "#AA6966"), (3.2, "#EC9B85"), (1.4, "#F7C6AC")]:
            line(d, "none", c, w)
    for y in np.arange(39, 44, 0.9):
        for x in (39, 48.8):
            line(f"M{x - 0.52} {y} h1.08", "none", "#B05C54", 0.28)
    oval(44, 47, 3.6, 2.5, "#7396BA", "#507AA6")
    for side, items in enumerate(
        [
            [
                (40.7, 7, "Brain"),
                (41, 14, "Oral"),
                (37.9, 26, "Lung"),
                (38.9, 32, "Liver"),
                (31.4, 35, "Blood"),
                (39.1, 42, "Colon"),
                (38.8, 62, "Joint"),
            ],
            [
                (45, 11.4, "Nose"),
                (45.6, 15, "Glands"),
                (45, 27, "Heart"),
                (49, 32, "Stomach"),
                (49.2, 36, "Kidney"),
                (46, 41, "Ileum"),
                (52, 54, "Skin"),
            ],
        ]
    ):
        for j, (x, y, t) in enumerate(items):
            lab = 66 if side else 22
            yy = 5 + j * 10.1
            mid = 57 if side else 31
            a.plot([x, mid - 0.5, lab], [y, yy, yy], lw=0.45, color="#5B5053")
            oval(x, y, 1.05, 1.05, "#53374A", "white")
            a.text(
                lab + (0.65 if side else -0.65),
                yy - 1.6,
                t,
                ha="left" if side else "right",
                va="center",
                weight="bold",
            )
            a.text(
                lab + (0.65 if side else -0.65),
                yy + 2,
                m[t],
                ha="left" if side else "right",
                va="center",
            )


def wheel(a, d):
    a.set_aspect("equal")
    a.set(xlim=(0, 94), ylim=(0, 67))
    a.axis("off")
    center = (31, 34)
    n = 0
    step = 360 / (258 + 1.25 * 33)
    order = d.groupby("lineage").n.sum().sort_values(ascending=False)
    ramp = Cmap.from_list("ramp", [BLUE, "#EADBED", PURPLE])
    for i, label in enumerate(order.index):
        t = d[d.lineage == label].sort_values("n", ascending=False)
        u = 90 - n * step
        c = LINE[label]
        a.add_patch(Wedge(center, 16, u - len(t) * step, u, width=3.4, color=c, lw=0))
        for j, r in enumerate(t.itertuples()):
            ang = u - j * step
            for r1, r2, co in [
                (16.6, 20, ramp(r.nucleus / r.n)),
                (20.65, 20.65 + 1.66 * max(0.3, np.log10(r.n) - 1), c),
            ]:
                a.add_patch(
                    Wedge(center, r2, ang - 0.935 * step, ang, width=r2 - r1, fc=co, ec="none")
                )
        n += len(t) + 1.25
    for dy, t in [(4.4, "258"), (0, "named"), (-4.1, "clusters")]:
        a.text(
            31,
            34 + dy,
            t,
            ha="center",
            va="center",
            size=11 if dy > 0 else 9,
            weight="bold" if dy > 0 else "normal",
        )

    def tx(y, s, b=False):
        a.text(62, y, s, ha="left", va="center", weight="bold" if b else "normal")

    tx(62, "Outer bars", True)
    tx(57.8, "Profiles per cluster")
    for i, ex in enumerate([2, 4, 6]):
        a.add_patch(Rectangle((64 + 9 * i, 47.5), 4, (ex - 1) * 1.66, color=TEAL, lw=0))
        a.text(66 + i * 9, 45, ["100", "10k", "1M"][i], ha="center", va="center")
    tx(38, "Middle ring", True)
    tx(33.8, "Nuclei (%)")
    a.imshow(np.arange(201)[None, :], cmap=ramp, extent=(62, 89, 28, 30.4), aspect="auto")
    for x, t in [(62, "0"), (75.5, "50"), (89, "100")]:
        a.text(x, 25.4, t, ha="center", va="center")
    tx(18.5, "Inner ring", True)
    tx(14, "33 cell classes")
    for i, k in enumerate(list(order.index)):
        a.add_patch(
            Rectangle((62 + (i % 11) * 2.59, 8.9 - 2.66 * (i // 11)), 2.5, 2.5, lw=0, fc=LINE[k])
        )
    a.set_aspect("equal")
