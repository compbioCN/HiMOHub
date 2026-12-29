"""Original vector icons for the eight assay families."""

from newmap import *
from art14 import Pen
from matplotlib.path import Path as MPath
from matplotlib.patches import PathPatch, Ellipse, Rectangle, Wedge, FancyBboxPatch
from fontTools.svgLib.path import parse_path


def icons(a, i, x, y, sc=1):
    def line(d, fill="none", stroke="#2D5367", w=0.64):
        pen = Pen()
        parse_path(d, pen)
        v = np.array(pen.v, dtype=float) * sc + [x, y]
        a.add_patch(
            PathPatch(
                MPath(v, pen.c),
                facecolor=fill,
                edgecolor=stroke,
                lw=w,
                capstyle="round",
                joinstyle="round",
            )
        )

    def o(u, v, r, col, border="none", yy=None, angle=0, w=0.5):
        a.add_patch(
            Ellipse(
                (x + u * sc, y + v * sc),
                r * 2 * sc,
                (yy or r) * 2 * sc,
                angle=angle,
                facecolor=col,
                edgecolor=border,
                lw=w,
            )
        )

    def l(X, Y, c, w=0.6):
        a.plot(
            x + np.array(X) * sc,
            y + np.array(Y) * sc,
            c=c,
            lw=w,
            solid_capstyle="round",
            solid_joinstyle="round",
        )

    if i == 0:
        o(-4, 0, 4.25, "#b9ddee", "#3a81a4")
        o(-4, 0, 3.7, "#d8f0f5", "#8dbdcc")
        o(-4.7, -0.4, 2.3, "#786eae", "#4b4787", 1.85, -30)
        o(-5.45, -0.8, 0.68, "#afa9dd")
        o(-5.4, 0.45, 0.35, "#574e87")
        o(-3.6, -1, 0.28, "#574e87")
        for t in [-1.5, 0.6, 2.3]:
            l([-2.8, -2.3, -1.8], [t, t + 0.35, t - 0.1], TEAL, 0.72)
        u = np.linspace(-1, 8.4, 81)
        v = -0.87 * np.sin(u * 1.55) - 0.44 * u + 1.0
        for j in range(3, 80, 6):
            l(
                [u[j], u[j] - 0.15],
                [v[j], v[j] - 1.3],
                [GOLD, TEAL, PURPLE, RED][int(j / 6) % 4],
                0.98,
            )
        l(u, v, BLUE, 1.15)
        for j, (m, k) in enumerate([(1.9, 3.2), (4, 3.2), (6.1, 3.2), (8.2, 3.2)]):
            l([m, m], [k, k - [1.4, 2.9, 1.7, 3.45][j]], [TEAL, GOLD, BLUE, RED][j], 2.9)
    if i == 1:
        line("M-8.1 1 L-1.5 -2.6 L8.1 .7 L8.1 2 L1.4 5.2 L-8.1 2.2 Z", "#91bfcf", "#6194aa")
        line("M-8.1 1 L-1.5 -2.6 L8.1 .7 L1.4 4.05 Z", "#e9f7fa", "#648daa")
        line(
            "M-6.3 .25 Q-5 -2.1 -3 -1.65 C-1.3 -2.2 .8 -1.9 1.6 -.62 C3.1 -1.6 6 -.2 5 1.1 Q3.5 2.6 .1 2.05 Q-2.45 2.49 -6.3 .25 Z",
            "#f3ccdc",
            "#c68bb0",
        )
        for r in range(3):
            for j in range(5):
                o(
                    -5.4 + 1.6 * j + 1.2 * r,
                    0.34 * j - 0.63 * r - 0.25,
                    0.43,
                    [RED, PURPLE, TEAL, "#ad66a6"][(j + r * 2) % 4],
                    yy=0.28,
                )
        for m, v in [(-5, -1.8), (4.8, 0.0)]:
            l([m, m], [v, v - 2.9], TEAL, 0.6)
        for r in range(3):
            for j in range(5):
                o(
                    -5.4 + 1.6 * j + 1.2 * r,
                    0.34 * j - 0.63 * r - 3.18,
                    0.52,
                    [RED, PURPLE, TEAL, "#ad66a6"][(j + r * 2) % 4],
                    yy=0.37,
                )
    if i == 2:
        path = "M-5 3 C-2.6 4.4 -4 -3 1.3 -4.3 Q5.6 -5 6.5 -2.4 C7.5 .5 1.4 1.5 .8 .3 C-.2 -1.3 2.5 -2 2.4 -1 Q2.2 .1 3 2.9 C3.75 5.9 -1 4.7 -2.3 2.7 Q-5.4 -.1 -4.8 -3.8 Q-2 -6.1 .1 -2.5 C2 1.3 -4.4 4.7 -6.4 1 C-8.2 -1.7 -5 -2.5 -3.1 -.65 L-1 .1"
        for c, w in [("#504583", 2.15), ("#bfa5dd", 1.22)]:
            line(path, stroke=c, w=w)
        for m, s in [(-5.2, -1), (-3, 1)]:
            for j in range(6):
                u = np.linspace(-np.pi, np.pi, 16)
                l(
                    m + 1.1 * np.sin(u) + j * 1.13,
                    1.35 * np.cos(u) - 0.46 * j + s,
                    "#59769c" if s > 0 else "#9570b1",
                    1,
                )
    if i == 3:
        for m, y0, angle in [(-5, -2, -32), (5, -2, 32), (0, 2.5, 0)]:
            arc = np.linspace(-1, 1, 16)
            for t in [-0.52, 0.52]:
                u = np.array([-4.0, 0.0, 0.0, 0.0, 4.0]) + t
                v = np.array([-4.0, 0.15, 4.0, 0.15, -4.0])
                l(u, v, "#ab4c46", 2.25)
                l(u, v, "#efa589", 1.3)
        for k in [-1, 1]:
            l([3 * k, 4 * k], [-3, -4], "#8a5fa4", 2.45)
            l([4.2 * k, 5.35 * k], [-1.8, -3.0], "#8a5fa4", 2.45)
            for q in [0.55, 1.35, 2.25]:
                l([(q + 1.85) * k, (q + 3.1) * k], [-q + 0.35, -q - 0.9], "#2f83ab", 1.3)
            o(5.7 * k, -4.4, 0.74, TEAL, "#437f79")
    if i == 4:
        u = np.linspace(-8, 8, 110)
        l(u, 1.1 * np.sin(u * 1.25) + 0.8, BLUE, 0.92)
        for m, v in [(-5.5, 1.15), (-0.6, 0.55), (4.2, 0.6)]:
            o(m, v, 2.07, "#b0a6d8", "#7061a5", 1.77)
            o(m - 0.52, v - 0.55, 0.77, "#d7cbf1")
            for j in [-0.75, 0.0, 0.72]:
                l(m + np.array([-2, 0, 2]), v + np.array([0.58, 0.0, -0.47]) + j, "#276d9f", 0.68)
            for j in [-0.8, 0.65]:
                l([m + j, m + 1.15 * j, m + 2 * j], [v - 1.5, v - 3.55, v - 3.98], "#8a7eb8", 0.62)
                o(m + 2 * j, v - 3.98, 0.68, GOLD if m > 0 else "#e59166", "#a86543", w=0.47)
    if i == 5:
        u = np.linspace(-8, 8, 240)
        v = 2.8 * np.sin(0.65 * u)
        for j in range(6, 240, 14):
            l([u[j]] * 2, [v[j], -v[j]], [TEAL, BLUE, TEAL, "#88b3d6"][j // 14 % 4], 1.0)
        for s, c in [(1, "#5a86b5"), (-1, TEAL)]:
            l(u, s * v, c, 2.18)
            l(u, s * v - 0.22, "#cbe9e8", 0.56)
        o(2.45, 0, 1.06, "#f3be67", "#c67734")
        o(2.2, -0.3, 0.36, "#fff6dd")
    if i == 6:
        rad = np.pi * np.arange(7) / 3
        for u, v in [(-3.1, 0), (1.58, 0.0)]:
            l(u + np.sin(rad) * 2.7, v + np.cos(rad) * 2.7, "#427b6d", 1)
            l(u + np.sin(rad[1:3]) * 2.15, v + np.cos(rad[1:3]) * 2.15, "#427b6d", 0.5)
            for j in range(6):
                o(u + np.sin(rad[j]) * 2.7, v + np.cos(rad[j]) * 2.7, 0.83, "#87c3aa", "#407878")
        for m, v, u, w in [
            (-5.4, -1.3, -6.7, -3.5),
            (-3.1, 2.7, -3.8, 4.4),
            (3.92, -1.36, 6, -2.72),
            (6, -2.72, 7.26, -0.36),
        ]:
            l([m, u], [v, w], "#4d8477", 1.0)
            o(u, w, 0.87, RED if w < 0 else GOLD, "#ac6244")
    if i == 7:
        line("M2 1 C5 1 4 5 6 4 Q8 3.4 7 2.2 M4 -1 C8 .4 5.8 -3 8 -3.5", "none", "#779ba6", 0.61)
        for m, v, c, t in [
            (-4, -1, "#8ab6d6", -31),
            (2, -2, "#96c8bb", 26),
            (-1.6, 2.45, "#d2b4d8", 12),
        ]:
            o(m, v, 3.53, c, "#476e87", 1.74, t, 0.75)
            o(m, v, 2.99, "#ffffff88", "none", 1.25, t)
            angle = t * np.pi / 180
            for j in range(6):
                q = (j - 2.5) * 0.74
                o(m + q * np.cos(angle), v + q * np.sin(angle) + 0.47 * (-1) ** j, 0.29, "#477386")


def drawd(p, y, h):
    tab = pd.read_table(prev / "overview/assays.tsv")
    assert tab.entries.sum() == 3151 and len(tab) == 25
    tab.to_csv(here / "assays.tsv", sep="\t", index=False)
    a = p.panel("D", (0, y, 183, h), "Multi-omics resources", (0, 0, 0, 0))
    a.axis("off")
    a.set(xlim=(0, 183), ylim=(h, 0))
    a.text(181, 3.1, "3,151 registrations across 25 assays", ha="right", va="center")
    titles = [
        "RNA",
        "Spatial",
        "Proteins",
        "Receptors",
        "Epigenetics",
        "Genetics",
        "Metabolism",
        "Microbiota",
    ]
    col = [BLUE, TEAL, PURPLE, RED, "#7a6aaa", "#5986b6", "#599874", "#647da7"]
    width = [27, 23, 24, 20, 24, 19, 24, 22]
    names = [
        "sc/snRNA",
        "Bulk RNA",
        "Array",
        "Small RNA",
        "Targeted",
        "ncRNA",
        "Spatial RNA",
        "Protein",
        "Histology",
        "Proteome",
        "Panel",
        "CITE/AbSeq",
        "Flow",
        "CyTOF",
        "TCR/BCR",
        "DNAme",
        "ATAC",
        "ChIP",
        "GWAS",
        "eQTL",
        "pQTL",
        "Metabolites",
        "Lipids",
        "16S",
        "HOMIM",
    ]
    tab["display"] = names
    for i, (c, g) in enumerate(tab.groupby("class", sort=False)):
        u = sum(width[:i])
        w = width[i]
        x = u + w / 2
        if i:
            a.plot([u, u], [7.3, h - 2], color="#d6dee2", lw=0.43)
        icons(a, i, x, 11.4, 0.85)
        a.text(x, 17.8, titles[i], size=9, weight="bold", ha="center", va="center")
        a.plot([x - w * 0.37, x + w * 0.37], [20, 20], lw=1.23, c=col[i], solid_capstyle="round")
        for j, r in enumerate(g.itertuples()):
            yy = 22.25 + j * 3.07
            a.text(x, yy, r.display + " " + f"{r.entries:,}", ha="center", va="center")
