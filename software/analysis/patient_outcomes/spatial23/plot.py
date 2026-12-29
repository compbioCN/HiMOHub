from himofig import *
from matplotlib.lines import Line2D
from matplotlib.colors import LinearSegmentedColormap
import qa_pdf

D = HERE / "spatial23"
Q = D / "private"
O = D / "public"


def tab(k):
    return pd.read_table(O / f"Space23_{k}.tsv")


def load(k):
    return pd.read_pickle(Q / f"{k}.pkl")


def stars(q):
    return "***" if q < 0.001 else "**" if q < 0.01 else "*" if q < 0.05 else ""


p = Page("S56", 241)


def legend(a, labels, cols, pos=0.5):
    h = [Line2D([], [], marker="o", color=c, ms=4.4, lw=0) for c in cols]
    a.legend(
        h,
        labels,
        ncol=len(h),
        loc="lower center",
        bbox_to_anchor=(pos, 1.028),
        handlelength=0.6,
        columnspacing=0.72,
        borderaxespad=0,
        borderpad=0,
        handletextpad=0.3,
    )


def forest(a, t, labels, colors, xlabel, xlim, ticks):
    a.axvline(0, lw=0.72, color="k", ls=":")
    for j, v in enumerate(t.itertuples()):
        c = colors[j % len(colors)]
        a.plot([v.lo, v.hi], [j, j], lw=1.25, c=c)
        a.scatter(v.effect, j, ec=c, fc=c if v.q < 0.05 else "white", s=18, lw=1.1, zorder=3)
        if v.q < 0.05:
            a.annotate(
                stars(v.q),
                (v.hi, j),
                xytext=(2, -1.6),
                textcoords="offset points",
                size=9,
                va="center",
            )
    a.set(
        ylim=(len(t) - 0.4, -0.6),
        xlabel=xlabel,
        yticks=np.arange(len(t)),
        yticklabels=labels,
        xlim=xlim,
        xticks=ticks,
    )
    a.tick_params(axis="y", length=0)
    a.spines["left"].set_visible(False)


f = load("fov").query('group=="disease"').copy()
pick = f.loc[f[["IgG", "IgA", "Residency", "C1Q", "Fib. inflammation"]].min(1).idxmax()]
m = dict(np.load(Q / f"seg{pick.record}.npz"))
ix = m["field"] == pick.field
for j, (name, keys, labels, colors) in enumerate(
    [
        (
            "Colon cell types",
            ["Plasma", "Myeloid", "T cell", "Fibroblast"],
            ["PC", "M", "T", "Fib."],
            [PURPLE, GOLD, TEAL, BLUE],
        ),
        (
            "Plasma cell isotypes",
            ["IgG", "IgA", "Fibroblast"],
            ["IgG", "IgA", "Fib."],
            [RED, TEAL, BLUE],
        ),
        (
            "Marker-positive cells",
            ["C1Q", "Residency", "Fib. inflammation"],
            ["C1Q", "Res. T", "Fib. RNA"],
            [GOLD, TEAL, BLUE],
        ),
    ]
):
    a = p.panel("ABC"[j], (61 * j, 0, 61, 67), name, (2.7, 13, 2.7, 1.7))
    xy = m["xy"]
    a.scatter(*xy[ix].T, s=2.6, c="#DFE4EC", lw=0, rasterized=True)
    for k, c in zip(keys, colors):
        a.scatter(
            *xy[ix & m[k]].T,
            s=4 if k not in ["IgA", "Residency"] else 6,
            c=c,
            lw=0,
            rasterized=True,
        )
    a.set_aspect("equal")
    a.axis("off")
    a.margins(0.01)
    legend(a, labels, colors)
v = load("isotype").query('group=="disease"')
for j, (k, title) in enumerate(
    [("Fibroblast", "Fibroblasts"), ("Fib. inflammation", "Fibroblast RNA")]
):
    a = p.panel("DE"[j], (j * 42, 68, 42, 53), title, (13 if j == 0 else 9, 10, 4, 10))
    data = v[v.partner == k]
    a.axhline(0, color="k", lw=0.6, ls=":")
    for t in data.itertuples():
        a.plot([0, 1], [t.IgA, t.IgG], lw=1, c=BLUE if t.record < 3 else TEAL, marker="o", ms=3)
    a.set(
        xticks=[0, 1],
        xticklabels=["IgA", "IgG"],
        xlim=(-0.3, 1.3),
        ylim=(-0.14, 0.31),
        yticks=[-0.1, 0, 0.1, 0.2],
    )
    if j == 0:
        a.set_ylabel("log2 enrichment")
    a.text(0.5, 0.98, "q < 0.001", va="top", ha="center", transform=a.transAxes)
keys = [
    "Fibroblast",
    "Fib. inflammation",
    "Inflam. fibroblasts",
    "Myeloid",
    "C1Q",
    "T cell",
    "Residency",
]
labs = ["Fib.", "Fib. RNA", "Fib. label", "Myeloid", "C1Q", "T cell", "Res. T"]
cl = [BLUE] * 3 + [GOLD] * 2 + [TEAL] * 2
for j, (region, title) in enumerate([("proximal", "IgG versus IgA")]):
    a = p.panel("FG"[j], (84 + 49.5 * j, 68, 49.5, 53), title, (17.2, 9, 3, 13))
    h = tab("plasma").query("region==@region").set_index("partner").loc[keys]
    forest(a, h, labs, cl, "Difference (pp)", (-2.45, 1.24), [-2, -1, 0, 1])
a = p.panel("G", (133.5, 68, 49.5, 53), "IgG clustering", (14.5, 9, 7, 11))
z = load("conditional").query("model=='Base' and partner=='IgG plasma'")
a.axhline(0, color="k", ls=":", lw=0.6)
for v in z.itertuples():
    a.plot(
        [0, 1], [v.proximal, v.outer], lw=1.2, c=BLUE if v.dx == "CD" else TEAL, marker="o", ms=3
    )
a.set(
    xticks=[0, 1],
    xticklabels=["Near", "Outer"],
    ylabel="IgG excess (pp)",
    ylim=(-1, 24),
    xlim=(-0.28, 1.28),
    yticks=[0, 5, 10, 15, 20],
)
a.text(0.5, 0.98, "q = 0.011", va="top", ha="center", transform=a.transAxes)
# Program-positive subsets, in contrast to lineage-only enrichment.
subset = [
    ("C1Q", "Fib. inflammation"),
    ("C1Q", "Residency"),
    ("Residency", "Fib. inflammation"),
    ("Plasma", "C1Q"),
    ("Plasma", "Residency"),
    ("Plasma", "Fib. inflammation"),
]
subnames = [
    "C1Q : Fib. RNA",
    "C1Q : Res. T",
    "Res. T : Fib. RNA",
    "PC : C1Q",
    "PC : Res. T",
    "PC : Fib. RNA",
]
for j, org in enumerate(["Colon", "Kidney"]):
    a = p.panel("HI"[j], (j * 61, 122, 61, 57), org + " proximity", (26, 9, 3, 13))
    t = tab("proximity").query("organ==@org").set_index(["first", "second"]).loc[subset]
    forest(
        a,
        t,
        subnames,
        [BLUE if j == 0 else PURPLE],
        "log2 enrichment",
        (-0.21, 0.57),
        [-0.2, 0, 0.2, 0.4],
    )
a = p.panel("J", (122, 122, 61, 57), "Beyond lineage proximity", (26, 14, 4, 13))
t = tab("specificity")
z = pd.concat(
    [
        t[t.organ == org].set_index(["first", "second"]).loc[subset[:3]]
        for org in ["Colon", "Kidney"]
    ]
)
forest(
    a,
    z,
    subnames[:3] * 2,
    [BLUE] * 3 + [PURPLE] * 3,
    "Change (log2)",
    (-0.132, 0.205),
    [-0.1, 0, 0.1],
)
a.axhline(2.5, c="k", lw=0.55)
legend(a, ["Colon", "Kidney"], [BLUE, PURPLE], 0.16)
pairs = [
    ("Myeloid", "T cell"),
    ("Myeloid", "Fibroblast"),
    ("T cell", "Fibroblast"),
    ("Plasma", "T cell"),
    ("Plasma", "Myeloid"),
    ("Plasma", "Fibroblast"),
    *subset[:3],
]
pairlabels = ["M : T", "M : Fib.", "T : Fib.", "PC : T", "PC : M", "PC : Fib.", *subnames[:3]]
cm = LinearSegmentedColormap.from_list("RNA", [BLUE, "#ffffff", RED])
a = p.panel("K", (0, 180, 66, 61), "Tissue RNA gradients", (27, 14, 3, 11))
h = tab("regional_gap")
v = h.pivot(index=["first", "second"], columns="src", values="effect").loc[pairs]
q = h.pivot(index=["first", "second"], columns="src", values="q").loc[pairs]
assert v.notna().all().all()
im = a.imshow(v.values, cmap=cm, aspect="auto", vmin=-0.12, vmax=0.12, interpolation="nearest")
a.tick_params(length=0)
a.spines[:].set_visible(False)
a.xaxis.tick_top()
a.set(
    xticks=[0, 1, 2],
    xticklabels=["Skin I", "Skin II", "RA"],
    yticks=range(len(v)),
    yticklabels=pairlabels,
)
i, j = np.where(q.values < 0.05)
a.scatter(j, i, c="black", s=9)
bar = p.fig.colorbar(
    im, cax=p.sub((29, 231.5, 30, 2)), ticks=[-0.12, 0, 0.12], orientation="horizontal"
)
bar.ax.tick_params(length=1, pad=1)
for j, (src, title) in enumerate([("Skin", "Lesional skin"), ("Joint", "RA synovium")]):
    a = p.panel("LM"[j], (66 + 58.5 * j, 180, 58.5, 61), title, (23, 9, 3, 13))
    t = tab("skin_gap") if j == 0 else h[h.src == "Synovium"]
    t = t.set_index(["first", "second"]).loc[pairs]
    forest(
        a,
        t,
        pairlabels[:6] + ["C1Q : Fib.", "C1Q : Res. T", "Res. T : Fib."],
        [TEAL if j == 0 else PURPLE],
        "Near − outer (z)",
        (-0.195, 0.19),
        [-0.1, 0, 0.1],
    )
p.save()
print(qa_pdf.audit("S56", HERE / "output")[0][:25])
