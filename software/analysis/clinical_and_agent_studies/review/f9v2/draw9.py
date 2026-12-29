"""HiMOHub figure 9. All numerical marks come from the V29 live queries and source tables."""

from himofig import *
from matplotlib.patches import (
    FancyBboxPatch,
    PathPatch,
    Circle,
    Ellipse,
    Rectangle,
    Polygon,
    FancyArrowPatch,
)
from matplotlib.path import Path as PathVector
from matplotlib.colors import to_rgb, LinearSegmentedColormap
from matplotlib.transforms import Affine2D
import math

DIR = Path(__file__).resolve().parent
V = ROOT / "response_endotypes"
navy = "#193956"
dark = "#164664"
pale = "#e9f3fa"
mint = "#e3f4ef"
ink = "#142d4b"
grn = "#087266"
peach = "#ffe0bc"
blue = "#216794"
purple = "#6356a7"
vermil = "#c55042"


def mix(c, v=0.6, b="white"):
    return tuple((1 - v) * np.array(to_rgb(c)) + v * np.array(to_rgb(b)))


def js(k):
    return json.loads((DIR / (k + ".json")).read_text())


def tab(f):
    return pd.read_csv(f, sep="\t")


def evidence(k, t):
    j = js(k)
    assert not j["error"] and j["plan"][0]["tool"] == t
    return j["results"][0]


pr = evidence("genes", "program")
dn = evidence("leave", "coordination")
base = evidence("unrestricted", "coordination")
ab = evidence("clinical", "clinical")
assert [r["id"] for r in js("origin")["results"]] == ["GSE193677", "GSE186507"]
expr = pd.DataFrame(js("sc_81")["rows"])
g = pr["representatives"].split("|")
lc = ["MonoMac", "DC", "NK", "T", "B", "Plasma"]
m = expr.pivot(index="gene", columns="lineage", values="mean").loc[g, lc]
assert (m.idxmax(axis=1) == "MonoMac").all() and expr.project.unique().tolist() == ["GEO/GSE163314"]
assert set(expr.groupby("lineage").profiles.first().loc[lambda x: x >= 100].index) == set(lc)
cells = m.div(m.max(axis=1), axis=0)
vals = tab(HERE / "review/public/Agent29_sources.tsv").query("program=='S100 response'").copy()
auds = (
    tab(V / "clinical28/public/Clinical28_auc.tsv")
    .query("version=='Full' and family=='Matched Blood' and scope=='Remission'")
    .set_index("model")
)
perf = tab(HERE / "review/public/Agent29_scores.tsv")
pairs = tab(HERE / "review/public/Agent29_pairs.tsv")
for s, ref in [(vals, base), (vals.query("source!='GSE163314'"), dn)]:
    assert (
        abs(s.r.mean() - ref["mean"]) < 1.0e-9
        and s.n.sum() == ref["records"]
        and len(s) == ref["sources"]
    )
assert np.allclose(auds.loc[["Marker", "Blood"]].auc, [ab["tissue"], ab["blood"]])
p = Page("F9", 246)
p.dir = Path(os.environ.get("F9_OUT", HERE / "output")) / "F9"


def section(l, x, y, w, h, t):
    a = p.panel(l, (x, y, w, h), t, (0, 0, 0, 0))
    a.set(xlim=(0, w), ylim=(h, 0))
    a.axis("off")
    return a


def txt(a, x, y, s, sz=9, b=False, align="left", **kw):
    return a.text(
        x,
        y,
        s,
        size=sz,
        ha=align,
        va="center",
        color="black",
        weight="bold" if b else "normal",
        linespacing=1.16,
        **kw,
    )


def mid(a, x, y, s, sz=9, b=False, **kw):
    return txt(a, x, y, s, sz, b, "center", **kw)


def seg(a, xx, yy, c=ink, lw=0.8, **kw):
    return a.plot(xx, yy, c=c, lw=lw, solid_capstyle="round", solid_joinstyle="round", **kw)[0]


def ell(a, x, y, w, h, col, edge="none", lw=0.6, rot=0, **kw):
    return a.add_patch(Ellipse((x, y), w, h, angle=rot, facecolor=col, edgecolor=edge, lw=lw, **kw))


def rect(a, x, y, w, h, col, edge="none", rad=0, lw=0.6, **kw):
    return a.add_patch(
        FancyBboxPatch(
            (x, y),
            w,
            h,
            boxstyle="round,pad=0,rounding_size=" + str(rad),
            facecolor=col,
            edgecolor=edge,
            lw=lw,
            **kw,
        )
    )


def path(a, x, y, pts, col, edge="none", lw=0.7, k=1, z=2):
    vs = []
    cs = []
    for t in pts:
        if len(t) == 2:
            vs.append(t)
            cs.append(1 if len(cs) == 0 else 2)
        else:
            vs.extend([t[i : i + 2] for i in range(0, 6, 2)])
            cs.extend([4] * 3)
    v = np.array(vs) * k + [x, y]
    return a.add_patch(
        PathPatch(
            PathVector(v, cs),
            facecolor=col,
            edgecolor=edge,
            lw=lw,
            capstyle="round",
            joinstyle="round",
            zorder=z,
        )
    )


def arrow(a, x, y, u, v, col=navy, lw=0.9):
    a.add_patch(
        FancyArrowPatch(
            (x, y),
            (u, v),
            arrowstyle="-|>",
            mutation_scale=8,
            edgecolor=col,
            facecolor=col,
            lw=lw,
            shrinkA=0,
            shrinkB=0,
        )
    )


def person(a, x, y, k):
    # Lab coat, folded lapels and stethoscope, with a recurring investigator in the three examples.
    def shape(pts, c, e="none", lw=0.5, z=3):
        path(a, x, y, pts, c, e, lw, k, z)

    def dot(dx, dy, w, h, fc, edge="none", lw=0.4, z=5):
        ell(a, x + dx * k, y + dy * k, w * k, h * k, fc, edge, lw, zorder=z)

    dot(0, 0, 13.8, 13.8, "#dfeff7")
    shape(
        [
            (-5.8, 5.1),
            (-5.8, 2.2, -3.3, 1.4, -1.2, 1.3),
            (1.2, 1.3),
            (3.3, 1.4, 5.7, 2.2, 5.8, 5.1),
            (1.5, 7.6, -2.6, 7.3, -5.8, 5.1),
        ],
        "white",
        navy,
        0.55,
    )
    shape([(-1.8, 1.3), (0, 5.65), (1.8, 1.3), (-1.8, 1.3)], BLUE)
    shape([(-1, 0), (-1, 1.75), (0, 2.5), (1, 1.75), (1, 0)], "#da8c67")
    dot(0, -2.2, 5, 6, "#f4bb94")
    shape(
        [
            (-2.4, -1.25),
            (-3.2, -3.2, -2.9, -5.75, -0.15, -5.65),
            (1, -5.75, 2, -5.4, 2.8, -5.95),
            (3.55, -4.2, 2.4, -4, 2.4, -3.6),
            (2.8, -3, 2.6, -1.5, 2.2, -1.1),
            (2, -1.9, 2, -3.1, 1.1, -3.8),
            (0.6, -3.2, -1.5, -3.25, -1.8, -2.8),
            (-2.4, -1.25),
        ],
        navy,
        z=6,
    )
    for side in [-1, 1]:
        dot(side * 1.12, -2.1, 1.87, 1.22, "#effaff", navy, 0.46, 7)
        dot(side * 1.06, -2.1, 0.43, 0.62, navy, z=8)
        shape(
            [
                (side * 1.3, 1.28),
                (side * 2.7, 1.7),
                (side * 2.1, 2.7),
                (side * 2.55, 3.2),
                (side * 0.4, 5.9),
            ],
            "none",
            BLUE,
            0.45,
            5,
        )
    shape([(-0.23, -2.15), (0.23, -2.15)], "none", navy, 0.5, 6)
    shape([(-3.38, 1.99), (-4.63, 5.9, -2.7, 5.9, -2.75, 4.26)], "none", grn, 0.52, 6)
    shape([(-0.57, -0.64), (-0.21, -0.33, 0.23, -0.33, 0.57, -0.64)], "none", navy, 0.3, 8)
    dot(-2.75, 4.25, 0.88, 0.88, TEAL, navy, 0.3, 6)


def agent(a, x, y, r=5):
    ell(a, x, y, 2 * r, 2 * r, "white", grn, 1.05, zorder=3)
    for i, (xx, yy, c) in enumerate(
        [(-0.31, -0.2, TEAL), (0.34, -0.25, BLUE), (0.08, 0.37, PURPLE)]
    ):
        ell(a, x + xx * r, y + yy * r, 0.75 * r, 0.7 * r, mix(c, 0.52), c, 0.56, zorder=4)
        ell(a, x + (xx + 0.06) * r, y + (yy - 0.04) * r, 0.34 * r, 0.4 * r, c, zorder=5)


def cell(a, x, y, i, k=1):
    cols = [LINE[z] for z in lc]
    c = cols[i]
    edge = mix(c, 0.4, navy)
    if i == 1:
        phi = np.linspace(0, 2 * np.pi, 181)
        r = (1.86 + 1.3 * ((np.cos(phi * 9) + 1) / 2) ** 4) * k
        a.add_patch(
            Polygon(
                np.c_[x + np.sin(phi) * r, y + np.cos(phi) * r],
                facecolor=mix(c, 0.67),
                ec=edge,
                lw=0.45,
            )
        )
    else:
        ell(a, x, y, 5.6 * k, 5.3 * k, mix(c, 0.64), edge, 0.65)
    if i in [0, 1]:
        path(
            a,
            x,
            y,
            [
                (-1.8, -0.6),
                (-1.4, -2.5, 1.9, -1.8, 1.6, -0.4),
                (1.4, 0.45, 0.4, -0.56, -0.1, 0.35),
                (-0.45, 0.8, 0.85, 1.5, 0.25, 1.81),
                (-0.95, 2.2, -2.5, 0.6, -1.8, -0.6),
            ],
            edge,
            k=k * (0.83 if i else 1),
        )
    else:
        ell(
            a,
            x + (-0.71 if i == 5 else -0.28) * k,
            y + 0.13 * k,
            (2.55 if i == 5 else 3.65) * k,
            3.22 * k,
            mix(edge, 0.23),
            edge,
            0.4,
            -25,
        )
    if i == 5:
        for h in range(3):
            path(
                a,
                x,
                y,
                [
                    (0.3 + 0.5 * h, -1.58),
                    (0.9 + 0.5 * h, -0.74, 1.15 + 0.5 * h, 0.5, 0.22 + 0.5 * h, 1.52),
                ],
                "none",
                edge,
                0.42,
                k,
            )
    for t in np.array([0.09, 0.31, 0.6, 1.15, 1.9, 2.7, 3.5, 4.32, 5.31, 5.75]):
        ell(a, x + k * 2.31 * np.cos(t), y + k * 2.12 * np.sin(t), 0.28 * k, 0.28 * k, c, zorder=3)


def database(a, x, y, k=1):
    for i in [2, 1, 0]:
        yy = y + (i - 1) * 2.05 * k
        path(
            a,
            x,
            yy,
            [(-4, -1), (-4, 1), (-3.6, 2.8, 3.6, 2.8, 4, 1), (4, -1)],
            mix(TEAL, 0.2 + i * 0.16),
            grn,
            0.62,
            k,
            3,
        )
        ell(a, x, yy - k, 8 * k, 2.3 * k, "#d9f2e7", grn, 0.58, zorder=4)


def book(a, x, y, k=1):
    for s in (-1, 1):
        path(
            a,
            x,
            y,
            [
                (0, -2.6),
                (1 * s, -3.5, 2.8 * s, -3.8, 4.55 * s, -3.48),
                (4.55 * s, 2.7),
                (2.6 * s, 2.4, 1.6 * s, 2.8, 0, 3.7),
                (0, -2.6),
            ],
            mix(BLUE, 0.82),
            BLUE,
            0.8,
            k,
        )
        for j in range(3):
            z = -1.48 + 1.31 * j
            path(
                a,
                x,
                y,
                [(s * 1, z), (1.8 * s, z - 0.44, 2.15 * s, z - 0.6, 3.5 * s, z - 0.51)],
                "none",
                BLUE,
                0.6,
                k,
                4,
            )


def mini(a, x, y):
    rect(a, x - 4.8, y - 4, 9.6, 8, mix(PURPLE, 0.90), purple, 0.8, 0.6)
    for j, (x0, w) in enumerate([(-1.35, 3.7), (0.9, 4.4), (-0.68, 4.9)]):
        yy = y + (j - 1) * 2.2
        seg(a, [x + x0 - w / 2, x + x0 + w / 2], [yy, yy], purple, 0.75)
        ell(a, x + x0, yy, 1.4, 1.4, purple)


def helix(a, x, y):
    t = np.linspace(0, 1, 240)
    v = t * 8 * np.pi * 0.8
    xx = x + (t - 0.5) * 22
    mid0 = y + 1.7 * np.sin(t * 6 + 1)
    ys = 3.4 * np.cos(v)
    for j in range(0, 240, 8):
        seg(
            a,
            [xx[j], xx[j]],
            [mid0[j] - ys[j], mid0[j] + ys[j]],
            [GOLD, PURPLE, TEAL, RED][j // 8 % 4],
            1.1,
        )
    for j in range(6):
        idx = (v >= j * np.pi) & (v <= (j + 1) * np.pi)
        for l, s in enumerate([1, -1]):
            seg(
                a,
                xx[idx],
                (mid0 + s * ys)[idx],
                [BLUE, PURPLE][l],
                2.2,
                zorder=3 if j % 2 == l else 2,
            )
            seg(
                a, xx[idx], (mid0 + s * ys)[idx] - 0.17, mix([BLUE, PURPLE][l], 0.7), 0.43, zorder=4
            )


def colon(a, x, y, k=0.95):
    # Anatomical schematic used next to the tissue and blood estimates.
    c = "#b25645"
    pink = "#f6b69f"
    path(
        a,
        x,
        y,
        [
            (-4.8, 1.5),
            (-4.5, 4, -1.3, 2.55, -1.75, 0.35),
            (-2.48, -2.44, 2.6, -2.22, 1.4, 0.75),
            (0.55, 2.9, -0.78, 3.4, -0.34, 5.1),
        ],
        "none",
        "#efb992",
        2.25,
        k,
    )
    centers = [
        (-4.5, 2.8),
        (-4.65, 1.14),
        (-4.83, -0.42),
        (-5.1, -2.12),
        (-4.75, -3.57),
        (-3.35, -4.2),
        (-1.75, -3.88),
        (0, -3.48),
        (1.66, -3.72),
        (3.17, -4.22),
        (4.55, -3.53),
        (4.71, -1.91),
        (4.44, -0.26),
        (4.08, 1.35),
        (3.53, 2.94),
        (2, 3.5),
        (0.54, 3.89),
        (0.22, 5.41),
    ]
    X, Y = np.array(centers).T
    seg(a, x + k * X, y + k * Y, c, 6.9 * k)
    for j, (xx, yy) in enumerate(centers[:-1]):
        ell(a, x + xx * k, y + yy * k, 2.72 * k, 2.8 * k, pink, c, 0.55, zorder=4)
    seg(a, x + k * X, y + k * Y, pink, 4.65 * k, zorder=5)
    for j, (xx, yy) in enumerate(centers[:-1]):
        ell(
            a,
            x + (xx - 0.39) * k,
            y + (yy - 0.55) * k,
            0.86 * k,
            0.57 * k,
            "#ffece2",
            rot=-20,
            zorder=6,
        )


def tube(a, x, y):
    rect(a, x - 2.6, y - 4.5, 5.2, 10.6, "#f8faff", navy, 2.44, 0.7)
    rect(a, x - 1.99, y - 0.44, 3.98, 5.85, RED, "none", 1.88)
    rect(a, x - 2.01, y - 1.2, 4.02, 3.1, "#c54339")
    ell(a, x, y - 1.18, 4, 0.93, "#fa9585")
    rect(a, x - 3.08, y - 5.55, 6.16, 2.8, mix(PURPLE, 0.25), purple, 0.45)
    for j in range(4):
        seg(a, [x - 1.8 + j * 1.2] * 2, [y - 5, y - 3.35], purple, 0.48)
    seg(a, [x - 1.27] * 2, [y - 0.32, y + 3.85], "white", 0.68)


def balloon(a, x, y, w, h, fill, outline):
    r = 2.1
    cx, cy = x, y + h / 2
    path(
        a,
        0,
        0,
        [
            (x + r, y),
            (x + w - r, y),
            (x + w, y, x + w, y, x + w, y + r),
            (x + w, y + h - r),
            (x + w, y + h, x + w, y + h, x + w - r, y + h),
            (x + r, y + h),
            (x, y + h, x, y + h, x, y + h - r),
            (x, cy + 1.6),
            (x - 3.4, cy + 2.55),
            (x, cy - 1.1),
            (x, y + r),
            (x, y, x, y, x + r, y),
        ],
        fill,
        outline,
        0.7,
        1,
        1,
    )


def qa(ax, q, answer, h, tool):
    person(ax, 9.8, 10.7, 0.86)
    balloon(ax, 19.5, 2, 66, 17, "#eef5fd", "#7fa6c1")
    txt(ax, 22, 10.5, q, 9.35, True, zorder=6)
    agent(ax, 9.8, 21.5 + (h - 23.5) / 2, 5)
    balloon(ax, 19.5, 21.5, 66, h - 23.5, "#e6f5ef", "#65ad99")
    txt(ax, 22, 25.6, tool, 9.25, True, zorder=6)
    txt(ax, 22, (27.5 + h - 2) / 2, answer, 9.16, zorder=6)


def main():
    a = section("A", 0, 0, 102, 45, "HiMOHub")
    txt(a, 29, 3.22, "260 single-cell and nuclear projects", 9.3)
    # Registered bins from the named atlas and the actual spatial example used in Fig. 6.
    seg(a, [7, 99], [7, 7], mix(BLUE, 0.68), 0.7)
    q = tab(ROOT / "reference_atlas/report/global.tsv.gz")
    assert q.n.sum() == 23031807
    f = (
        q.groupby(["x", "y", "lineage"], as_index=False, sort=False)
        .n.sum()
        .sort_values("n")
        .drop_duplicates(["x", "y"], keep="last")
    )
    mat = np.ones((900, 885, 4))
    mat[f.y, f.x, :3] = [to_rgb(LINE[z]) for z in f.lineage]
    a.imshow(
        mat,
        extent=(4.7, 30.7, 32.1, 7.9),
        interpolation="lanczos",
        origin="lower",
        aspect="auto",
        rasterized=True,
        zorder=0,
    )
    mid(a, 17.7, 35.2, "23,031,807", 10, True)
    mid(a, 17.7, 40.3, "cells and nuclei")
    xx = pd.read_pickle(V / "core28/private/map.pkl")
    r, xy, s, v, h = max(
        [z for z in xx if z[0][0] == "Skin I" and z[0][3] == "lesion"], key=lambda z: len(z[1])
    )
    sc = 21 / max(np.ptp(xy, axis=0))
    xy = (xy - (np.max(xy, axis=0) + np.min(xy, axis=0)) / 2) * sc
    cm = LinearSegmentedColormap.from_list("sp", [BLUE, "#f9ece0", RED])
    for dx, dy, co in [(-2, -2, "#d4e9ee"), (-1, -1, "#e8eff9"), (0, 0, "white")]:
        rect(a, 38.5 + dx, 10.5 + dy, 25, 21, co, "#638697", 1, 0.48)
    a.scatter(
        51 + xy[:, 0],
        21 + xy[:, 1],
        c=(v[:, 5] + v[:, 11]) * 0.5,
        s=0.99 * (sc * 72 / 25.4) ** 2,
        cmap=cm,
        vmin=-1.5,
        vmax=1.5,
        lw=0,
        marker="h",
        zorder=3,
    )
    mid(a, 50, 35.2, "85 programs", 10, True)
    mid(a, 50, 40.3, "Skin IFN map")
    helix(a, 83, 14)
    # Ball-and-stick molecule, with carbon, oxygen and nitrogen cues.
    for i, x in enumerate([78, 84.75]):
        ang = np.linspace(0, 2 * np.pi, 7) + np.pi / 6
        X = x + 3.9 * np.cos(ang)
        Y = 25 + 3.9 * np.sin(ang)
        seg(a, X, Y, navy, 1.2)
        for j, (xx, yy) in enumerate(zip(X[:-1], Y[:-1])):
            c = [TEAL, BLUE, PURPLE, RED][(j + 2 * i) % 4]
            ell(a, xx, yy, 2.15, 2.15, mix(c, 0.18), c, 0.48, zorder=4)
            ell(a, xx - 0.34, yy - 0.42, 0.67, 0.6, mix(c, 0.75), zorder=5)
    seg(a, [88, 91.5, 94], [23, 21, 23], navy, 1)
    ell(a, 91.5, 21, 2, 2, RED, zorder=3)
    ell(a, 94, 23, 2, 2, TEAL, zorder=3)
    mid(a, 83, 35.2, "Multi-omics", 10, True)
    mid(a, 83, 40.3, "3,063 tables")
    b = section("B", 102, 0, 81, 45, "HiMOAgent in team mode")
    seg(b, [7, 79], [7, 7], mix(grn, 0.61), 0.7)
    person(b, 10, 15.2, 0.82)
    arrow(b, 17.6, 15, 24, 15)
    rect(b, 25, 9.4, 37, 11.1, mint, grn, 2, 0.7)
    agent(b, 30.7, 14.95, 4.1)
    txt(b, 36.5, 15, "Supervisor", 9.6, True)
    seg(b, [43.5, 43.5], [20.5, 23], navy)
    seg(b, [14, 66], [23, 23])
    for x, hdr, fn in [(14, "Atlas", database), (40, "Research", book), (66, "Analysis", mini)]:
        arrow(b, x, 23, x, 26.2)
        fn(b, x, 31.4)
        mid(b, x, 39.75, hdr, 9.5, True)
    # Tool-supported examples. The left-hand answer is an edited summary of the returned evidence.
    a = section("C", 0, 45, 183, 57, "")
    p.titles["C"] = "S100 program genes in GSE163314"
    qa(
        a,
        "Which genes represent the\nS100 response program?",
        "S100A8 and S100A9 are among\nsix markers of this 30-gene\nprogram. All six showed the\nhighest mean expression in\nmonocytes and macrophages.",
        57,
        "Atlas and study plots",
    )
    txt(a, 90, 4.4, "GSE163314", 10, True)
    txt(a, 114.4, 4.4, "Blood", 9.5)
    txt(a, 160, 4.4, "Relative mean", 9, False, "center")
    cm = LinearSegmentedColormap.from_list(
        "heat", ["#f5f6fa", "#cedcee", "#87aacb", "#386ea5", "#323671"]
    )
    for i in range(40):
        rect(a, 151.0 + i * 0.47, 7, 0.49, 2.8, cm(i / 39))
    txt(a, 149, 8.45, "0", 9, False, "right")
    txt(a, 171, 8.45, "1")
    for j, lab in enumerate(["Mono/Mφ", "DC", "NK", "T", "B", "Plasma"]):
        x0 = [114.4, 125.7, 134.3, 142.9, 151.5, 161.7][j]
        cell(a, x0, 13.3, j, 1.05)
        mid(a, x0, 19.1, lab, 9)
    mid(a, 175.7, 19.1, "Max.", 9, True)
    for i, gene in enumerate(g):
        y0 = 24.3 + 5.47 * i
        txt(a, 106.2, y0, gene, 9, False, "right")
        edges = [107.8, 120.75, 129.95, 138.55, 147.15, 155.75, 167.55]
        for j, v0 in enumerate(cells.loc[gene].values):
            rect(a, edges[j] + 0.13, y0 - 2.55, edges[j + 1] - edges[j] - 0.26, 5.15, cm(float(v0)))
        txt(a, 180, y0, "%.3f" % m.loc[gene].max(), 9, False, "right")
    a = section("D", 0, 102, 183, 47, "")
    p.titles["D"] = "S100 coordination after excluding GSE163314"
    qa(
        a,
        "Does the S100 response still show\ncross-lineage coordination without\nGSE163314?",
        "Yes. Mean r was 0.202 across\n12 sources with 128 donor\nrecords (q = 0.022).",
        47,
        "Analysis after exclusion",
    )
    txt(a, 90, 4.2, "S100 coordination", 10, True)
    for st, c, x in [("Others", TEAL, 137), ("GSE163314", RED, 156.5)]:
        ell(a, x, 4, 2.2, 2.2, c)
        txt(a, x + 2.25, 4.1, st)
    fx = lambda v: 113 + (v + 0.13) * 96
    for val in [0]:
        seg(a, [fx(val)] * 2, [9, 36.5], "#586581", 0.65, linestyle="--", zorder=0)
    for i, (name, dc, df) in enumerate(
        [("All 13", base, vals), ("Retained 12", dn, vals[vals.source != "GSE163314"])]
    ):
        y = 12 + i * 14
        txt(a, 110.5, y + 1.95, name, 9.3, True, "right")
        pos = []
        for z in df.sort_values("r").itertuples():
            x = fx(z.r)
            for j in [0, -1, 1, -2, 2]:
                if all((x - u) ** 2 + (j - v) ** 2 * 4.18 > 4.12 for u, v in pos):
                    break
            pos.append((x, j))
            ell(a, x, y + 2.03 * j, 1.9, 1.9, RED if z.source == "GSE163314" else TEAL, zorder=3)
        y += 5.45
        seg(a, [fx(dc["low"]), fx(dc["high"])], [y] * 2, navy, 1.13)
        for v in [dc["low"], dc["high"]]:
            seg(a, [fx(v)] * 2, [y - 1, y + 1], navy, 0.9)
        x = fx(dc["mean"])
        a.add_patch(
            Polygon(
                [[x - 1.45, y], [x, y - 1.45], [x + 1.45, y], [x, y + 1.45]], color=navy, zorder=4
            )
        )
        txt(a, fx(dc["high"]) + 2.3, y, "%.3f" % dc["mean"], 9.2, True)
    seg(a, [fx(-0.12), fx(0.58)], [35.2, 35.2], "black", 0.66)
    for v in [-0.1, 0, 0.1, 0.2, 0.3, 0.4, 0.5]:
        seg(a, [fx(v)] * 2, [35.2, 36], "black", 0.64)
        mid(a, fx(v), 38.6, ("%g" % v).replace("-", "−"))
    mid(a, 146, 43.2, "Mean r (95% CI)", 9.5)
    a = section("E", 0, 149, 183, 50, "")
    p.titles["E"] = "Paired tissue and blood measurements in remission"
    qa(
        a,
        "In endoscopic remission, how well\ndo tissue and blood S100A8/A9\nidentify microscopic activity?",
        "Tissue RNA was more informative\nthan blood RNA. Histology showed\nactivity in 34 of 131 participants.",
        50,
        "Paired clinical comparison",
    )
    txt(a, 90, 4.3, "MSCCR", 10, True)
    txt(a, 108.5, 4.3, "131 participants", 9.5)
    fx = lambda v: 127 + (v - 0.35) * 81
    seg(a, [fx(0.5)] * 2, [9, 32], "#637895", 0.75, linestyle="--")
    for i, (name, md, code, cc, sketch) in enumerate(
        [("Gut", "Marker", "GSE193677", RED, colon), ("Blood", "Blood", "GSE186507", BLUE, tube)]
    ):
        y = 13 + i * 13.7
        sketch(a, 96.1, y)
        txt(a, 103.4, y - 2, name, 9.4, True)
        txt(a, 103.4, y + 2.3, code)
        r = auds.loc[md]
        seg(a, [fx(r.lo), fx(r.hi)], [y] * 2, cc, 1.5)
        for z in [r.lo, r.hi]:
            seg(a, [fx(z)] * 2, [y - 0.98, y + 0.98], cc, 1)
        ell(a, fx(r.auc), y, 2.95, 2.95, cc, "white", 0.55, zorder=4)
        mid(
            a,
            fx(r.auc),
            y - 3.72,
            "%.3f" % r.auc,
            9.5,
            True,
            bbox=dict(fc="white", ec="none", pad=0.5),
        )
    seg(a, [fx(0.35), fx(1)], [33, 33], "black", 0.65)
    for t in [0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1]:
        seg(a, [fx(t)] * 2, [33, 33.8], "black", 0.63)
        mid(a, fx(t), 36.35, "%g" % t)
    mid(a, 152.25, 40.75, "AUROC (95% CI)", 9.3)
    txt(a, 91, 46.4, "Paired difference  0.281 (0.145–0.418)     q = 0.00011", 9.25, True)
    a = section("F", 0, 200, 88, 46, "Complete answers on 120 tasks")
    for j, (k, name, c) in enumerate(
        [("single", "Single", TEAL), ("team", "Team", PURPLE), ("rules", "Rules", GOLD)]
    ):
        r = perf[(perf.scope == "Overall") & (perf["mode"] == k)].iloc[0]
        y = 12.25 + 8.3 * j
        txt(a, 21.8, y, name, 9, False, "right")
        rect(a, 23, y - 2.78, 46 * r.accuracy, 5.56, mix(c, 0.25))
        seg(a, [23 + 46 * r.lo, 23 + 46 * r.hi], [y] * 2, "black", 1)
        ell(a, 23 + 46 * r.accuracy, y, 1.8, 1.8, "black", zorder=4)
        txt(a, 86.6, y, str(int(r.correct)) + "/120", 9.1, True, "right")
    seg(a, [23, 69], [34.3] * 2, "black", 0.65)
    for v in [0, 0.25, 0.5, 0.75, 1]:
        x = 23 + 46 * v
        seg(a, [x] * 2, [34.3, 35.2], "black", 0.6)
        mid(a, x, 37.5, str(int(100 * v)))
    mid(a, 46, 42.6, "Correct tasks (%)", 9.6)
    a = section("G", 89, 200, 94, 46, "Paired differences in accuracy")
    xx = lambda x: 29 + (x + 10) * 1.045
    seg(a, [xx(0)] * 2, [8, 34.3], navy, 0.62, linestyle="--")
    for j, (s, c) in enumerate(
        zip(["Single vs team", "Single vs rules", "Team vs rules"], [TEAL, TEAL, PURPLE])
    ):
        y = 12.25 + 8.3 * j
        r = pairs.iloc[j]
        txt(a, 26.6, y, s, 9, False, "right")
        seg(a, [xx(r.lo * 100), xx(r.hi * 100)], [y] * 2, c, 1.52)
        ell(a, xx(r.difference * 100), y, 2.86, 2.86, c, "black", 0.4, zorder=3)
        txt(a, 93, y, "%.2g" % r.q, 9.3, False, "right")
    txt(a, 93, 5, "BH q", 9, True, "right")
    seg(a, [xx(-10), xx(38)], [34.3] * 2, "black", 0.6)
    for v in [-10, 0, 10, 20, 30]:
        seg(a, [xx(v)] * 2, [34.3, 35.2], "black", 0.65)
        mid(a, xx(v), 37.5, str(v).replace("-", "−"))
    mid(a, xx(14), 42.6, "Percentage points", 9.6)
    p.save()
    import pymupdf as pdf

    for f in [p.dir / "F9.pdf", *sorted((p.dir / "panels").glob("F9*.pdf"))]:
        with pdf.open(f) as doc:
            panel = doc[0]
            for code, term in [
                ("GSE163314", "GSE163314"),
                ("GSE193677", "GSE193677"),
                ("GSE186507", "GSE186507"),
                ("GSE206391", "Skin IFN map"),
            ]:
                for rect0 in panel.search_for(term):
                    panel.insert_link(
                        dict(
                            kind=pdf.LINK_URI,
                            uri="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=" + code,
                            **{"from": rect0},
                        )
                    )
            if doc.is_dirty:
                doc.saveIncr()
    with pdf.open(p.dir / "F9.pdf") as doc:
        assert len({x["uri"] for x in doc[0].get_links()}) == 4
        text = " ".join(doc[0].get_text().split())
        # Text objects may span more than one line.
        for k in ["genes", "leave", "clinical"]:
            q = js(k)["question"]
            assert q in text, (q, text[:500])


if __name__ == "__main__":
    main()
