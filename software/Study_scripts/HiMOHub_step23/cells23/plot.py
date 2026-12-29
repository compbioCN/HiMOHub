"""Assemble S55 at final print size."""

from himofig import *
from profiles import pair, extract, load
from matplotlib.colors import LinearSegmentedColormap
import qa_pdf

D = HERE / "cells23"
Q = D / "private"
O = D / "public"


def table(k):
    return pd.read_table(O / f"Cell23_{k}.tsv")


def qtxt(q):
    return "q < 0.001" if q < 0.001 else f"q = {q:.3f}"


def forest(a, t, labels, col, xlabel, ticks, limits):
    a.axvline(0, ls=":", c="k", lw=0.65)
    for j, v in enumerate(t.itertuples()):
        c = col[j % len(col)]
        a.plot([v.lo, v.hi], [j, j], color=c, lw=1.2)
        a.scatter(v.beta, j, s=23, ec=c, fc=c if v.q < 0.05 else "white", lw=1, zorder=4)
        if v.q < 0.05:
            a.annotate(
                "***" if v.q < 0.001 else "**" if v.q < 0.01 else "*",
                (v.hi, j),
                xytext=(1.6, -1.6),
                textcoords="offset points",
                size=9,
                va="center",
            )
    a.set(
        yticks=range(len(t)),
        yticklabels=labels,
        ylim=(len(t) - 0.40, -0.60),
        xticks=ticks,
        xlim=limits,
        xlabel=xlabel,
    )
    a.spines["left"].set_visible(False)
    a.tick_params(axis="y", length=0)


def paired(a, v, c, labels, ylabel, q, lims, ticks):
    if lims[0] < 0:
        a.axhline(0, c="black", ls=":", lw=0.6)
    for row in v.values:
        a.plot([0, 1], row, marker="o", c=c, alpha=0.55, lw=0.75, ms=3)
    a.plot([0, 1], v.mean(), marker="D", ms=4, lw=1.65, c="black")
    a.set(
        xlim=(-0.44, 1.44),
        xticks=[0, 1],
        xticklabels=labels,
        ylim=lims,
        yticks=ticks,
        ylabel=ylabel,
    )
    a.text(0.5, 0.992, qtxt(q), va="top", ha="center", transform=a.transAxes)


def heat(a, d, ls, names, bound, x, y, w):
    a.tick_params(length=0)
    a.spines[:].set_visible(False)
    a.xaxis.tick_top()
    cols = ["II", "IN", "NN"]
    arr = lambda k: d.pivot(index="key", columns="history", values=k).loc[ls, cols].values
    z = arr("beta")
    assert np.isfinite(z).all()
    cols0 = LinearSegmentedColormap.from_list("Tissue", [BLUE, "#9FC8DF", "white", "#F9C195", RED])
    im = a.imshow(z, vmin=-bound, vmax=bound, aspect="auto", cmap=cols0)
    a.set_yticks(np.arange(len(names)), names)
    a.set_xticks([0, 1, 2], ["I–I", "I–N", "N–N"])
    i, j = np.where(arr("q") < 0.05)
    a.scatter(j, i, c="black", s=11)
    bar = p.fig.colorbar(
        im, cax=p.sub((x, y, w, 2.3)), orientation="horizontal", ticks=[-bound, 0, bound]
    )
    bar.ax.tick_params(length=1.7, pad=1)


p = Page("S55", 245)
m, sets, n, parts = load("282122")
t = pair(m)
x, y = extract(t, sets["Parent"])
d = table("changes")
f = table("adjusted").query('comparison=="IN vs NN" and endpoint=="Follow"')
for j, k in enumerate(["IgG", "IgA"]):
    a = p.panel("AB"[j], (j * 53, 0, 53, 56), k + " plasma cells", (13, 8, 3, 9))
    term = k + " dominant"
    z = t.join(pd.DataFrame({"a": x[term], "b": y[term]}))
    v = z[z.history == "IN"].groupby("donor")[["a", "b"]].mean()
    q = d[(d.signal == term) & (d.history == "IN") & (d.metric == "Parent")].q.item()
    paired(
        a,
        v,
        [PURPLE, TEAL][j],
        ["Before", "After"],
        "Plasma cells (%)",
        q,
        (-4, 118),
        [0, 25, 50, 75, 100],
    )
a = p.panel("C", (106, 0, 77, 56), "Heavy chain RNA in plasma cells", (28, 9, 4, 12))
h = table("partition").query('history=="IN"')
forest(
    a,
    h,
    [k + "  " + s for k in ["IgG", "IgA"] for s in ["Fraction", "RNA", "Total"]],
    [BLUE, RED, PURPLE],
    "Change (CP10k)",
    [-200, 0, 200, 400],
    (-300, 500),
)
a.axhline(2.5, c="k", lw=0.5)
a = p.panel("D", (0, 56, 57, 62), "Heavy chain RNA", (17, 13, 5, 14))
g = d[d.metric == "Isotypes"].copy()
g["key"] = g.signal
ls = ["IGHG1", "IGHG2", "IGHG3", "IGHG4", "IGHA1", "IGHA2"]
heat(a, g, ls, ls, 1.4, 22, 106, 24)
a = p.panel("E", (57, 56, 59, 62), "I–N versus N–N RNA", (16, 9, 4, 13))
forest(
    a,
    f[f.metric == "Isotypes"].set_index("signal").loc[ls],
    ls,
    [PURPLE] * 4 + [TEAL] * 2,
    "RNA difference",
    [-1, 0, 1, 2, 3],
    (-1.85, 3.77),
)
a = p.panel("F", (116, 56, 67, 62), "I–N versus N–N fractions", (22, 9, 4, 13))
ls = [
    "IgG dominant",
    "IgA dominant",
    "C1Q macrophages",
    "Inflammatory monocytes",
    "IL6 fibroblasts",
    "WNT2B fibroblasts",
]
labs = ["IgG cells", "IgA cells", "C1Q Mac", "Inflam. Mo", "IL6 Fib.", "WNT2B Fib."]
cc = [PURPLE, TEAL, LINE["MonoMac"], LINE["MonoMac"], LINE["Fibroblast"], LINE["Fibroblast"]]
forest(
    a,
    f[f.metric == "Parent"].set_index("signal").loc[ls],
    labs,
    cc,
    "Difference (pp)",
    [-20, 0, 20],
    (-26, 38),
)
values = {(k): u for code, k, u in pd.read_pickle(Q / "matched.pkl") if code == "282122"}
for i, (k, nm, col, tags, lim, ticks) in enumerate(
    [
        ("CCR6 T", "CCR6+ T cells", LINE["T"], ["T17", "Residency"], (-2.5, 2), [-2, -1, 0, 1]),
        (
            "C1Q macrophages",
            "C1Q macrophages",
            LINE["MonoMac"],
            ["CXCL9/10", "C1Q"],
            (-8.2, 2.6),
            [-8, -6, -4, -2, 0, 2],
        ),
        (
            "WNT2B fibroblasts",
            "WNT2B+ fibroblasts",
            LINE["Fibroblast"],
            ["Inflam.", "Niche"],
            (-3.8, 2.1),
            [-3, -2, -1, 0, 1],
        ),
    ]
):
    v = table("gaps").query('subtype==@k and history=="IN"').iloc[0]
    u = values[k]
    u = u[u.history == "IN"].groupby("donor")[[v.second, v["first"]]].mean()
    a = p.panel("GHI"[i], (i * 61, 119, 61, 52), nm, (13, 9, 5, 10))
    paired(a, u, col, tags, "RNA change", v.q, lim, ticks)
a = p.panel("J", (0, 172, 52, 73), "T cell programs", (29, 13, 3, 14))
h = table("depth")
h = h[h.subtype.isin(["CCR6 T", "GZMK T", "TRDC T"])].copy()
h["key"] = h.subtype + " " + h.program
s1 = [
    k + " T " + u for k in ["CCR6", "GZMK", "TRDC"] for u in ["T17", "Residency", "Effector", "IFN"]
]
s2 = [k + " " + u for k in ["CCR6", "GZMK", "TRDC"] for u in ["T17", "Resid.", "Effector", "IFN"]]
heat(a, h, s1, s2, 0.85, 23, 233, 21)
for y in [3.5, 7.5]:
    a.axhline(y, lw=1.4, color="white")
a = p.panel("K", (52, 172, 53, 73), "Recovery contrasts", (21, 10, 3, 14))
names = ["CCR6", "GZMK", "TRDC", "C1Q", "WNT2B", "CCR6 vs GZMK", "CCR6 vs TRDC"]
m = table("interactions").query('history=="IN vs II"').set_index("program").loc[names]
forest(
    a,
    m,
    ["CCR6", "GZMK", "TRDC", "C1Q", "WNT2B", "C − G", "C − T"],
    [LINE["T"]] * 3 + [LINE["MonoMac"], LINE["Fibroblast"], PURPLE, PURPLE],
    "Gap (log2)",
    [-1, 0, 2, 4],
    (-1.5, 6),
)
a.axhline(4.5, c="k", lw=0.5)
a = p.panel("L", (105, 172, 44, 73), "Rectal biopsies", (18, 10, 4, 14))
z = table("rectum").query('population=="All" and comparison=="R vs U" and metric=="Parent"')
forest(
    a,
    z.set_index("signal").loc[ls],
    ["IgG", "IgA", "C1Q", "Inf. Mo", "IL6", "WNT2B"],
    cc,
    "Gap (pp)",
    [-20, 0, 20, 40],
    (-28, 44),
)
a = p.panel("M", (149, 172, 34, 73), "Gut tissue", (9, 10, 4, 14))
h = table("bulk").query('signal=="Ig contrast"')
forest(
    a,
    h,
    ["W6", "W22", "W8", "M44"],
    [BLUE, BLUE, TEAL, TEAL],
    "IgG1 − IgA1",
    [-0.4, 0, 0.4],
    (-0.5, 0.79),
)
a.axhline(1.5, c="k", lw=0.5)
p.save()
print(qa_pdf.audit("S55", p.dir.parent)[0][:20])
