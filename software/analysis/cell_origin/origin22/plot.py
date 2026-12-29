from himofig import *
import qa_pdf
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.ticker import MaxNLocator

D = HERE / "origin22"
O = D / "public"
Q = D / "private"


def data(k):
    return pd.read_table(O / f"Cell_{k}.tsv")


p = Page("S51", 244)
cm = LinearSegmentedColormap.from_list("RNA", [BLUE, "#93c5e0", "#fffdf7", "#f5c388", RED])
grp = ["II", "IN", "NN", "Skin"]
gn = ["I–I", "I–N", "N–N", "Skin"]
colors = [RED, TEAL, BLUE, PURPLE]


def forest(a, u, labels, cs, span, xlabel, ticks=None):
    a.axvline(0, ls=":", color="k", lw=0.65)
    for j, r in enumerate(u.itertuples()):
        c = cs[j % len(cs)]
        a.plot([r.lo, r.hi], [j, j], c=c, lw=1.25)
        a.scatter(r.beta, j, s=21, c=c if r.q < 0.05 else "white", edgecolors=c, zorder=3)
        if r.q < 0.05:
            a.annotate(
                "***" if r.q < 0.001 else "**" if r.q < 0.01 else "*",
                (r.hi, j),
                xytext=(1.5, -1.2),
                textcoords="offset points",
                va="center",
                size=9,
            )
    a.set_yticks(range(len(u)), labels)
    a.tick_params(axis="y", length=0)
    a.set_ylim(len(u) - 0.42, -0.58)
    a.set_xlim(span)
    if ticks is None:
        a.xaxis.set_major_locator(MaxNLocator(4))
    else:
        a.set_xticks(ticks)
    a.set_xlabel(xlabel)
    a.spines["left"].set_visible(False)


def heat(tag, x, name, labels, ct, bound):
    ls, short = zip(*labels)
    a = p.panel(tag, (x, 0, 62, 78), name, (ct, 13, 4, 14))
    d = data("change")
    d = d[d.response.isin(ls)]

    def arr(k):
        return (
            d.pivot(index="response", columns="arm", values=k)
            .reindex(index=ls, columns=grp[:3])
            .values
        )

    v = arr("beta")
    assert np.isfinite(v).all()
    im = a.imshow(v, interpolation="nearest", aspect="auto", vmin=-bound, vmax=bound, cmap=cm)
    a.tick_params(length=0)
    a.set_yticks(range(len(ls)), short)
    a.set_xticks(range(3), gn[:3])
    a.xaxis.tick_top()
    a.spines[:].set_visible(False)
    y, z = np.where(arr("q") < 0.05)
    a.scatter(z, y, c="black", s=10)
    c = p.fig.colorbar(
        im,
        cax=p.sub((x + ct + 0.7, 66.5, 56 - ct, 2.4)),
        orientation="horizontal",
        ticks=[-bound, 0, bound],
    )
    c.ax.tick_params(length=2, pad=1)


heat(
    "A",
    0,
    "Gut cell fractions (pp)",
    [
        ("T", "T cells"),
        ("Cytotoxic T", "Cytotoxic T"),
        ("Regulatory T", "Regulatory T"),
        ("MonoMac", "Mono/Mac"),
        ("C1Q macrophages", "C1Q macrophages"),
        ("IFN monocytes", "IFN monocytes"),
        ("Fibroblast", "Fibroblasts"),
        ("Inflammatory fibroblast", "Inflam. fibroblasts"),
        ("IgG plasma", "IgG plasma"),
        ("IgA plasma", "IgA plasma"),
        ("Cycling plasma", "Plasmablasts"),
        ("Epithelial", "Epithelium"),
    ],
    30,
    19,
)
heat(
    "B",
    62,
    "Gut lineage RNA",
    [
        ("T Effector", "T effector"),
        ("T Residency", "T residency"),
        ("T IFN", "T IFN"),
        ("T T17", "T17"),
        ("MonoMac Chemokine", "M/M CXCL9/10"),
        ("MonoMac IFN", "M/M IFN"),
        ("MonoMac Infiltrate", "M/M S100"),
        ("Fibroblast Inflammatory", "Fib. inflammation"),
        ("Fibroblast IFN", "Fib. IFN"),
        ("Plasma IgG", "Plasma IgG"),
        ("Plasma IgA", "Plasma IgA"),
        ("Epithelial Barrier", "Epi. stress"),
        ("Epithelial IFN", "Epi. IFN"),
    ],
    28,
    4,
)
h = (
    data("contrast")
    .query('time=="Follow-up" and contrast=="IN vs NN" and measure=="Fraction"')
    .set_index("response")
)
a = p.panel("C", (124, 0, 59, 78), "I–N versus N–N", (22, 10, 3, 14))
keys = [
    "T",
    "Cytotoxic T",
    "MonoMac",
    "C1Q macrophages",
    "IFN monocytes",
    "Fibroblast",
    "Inflammatory fibroblast",
    "IgA plasma",
    "IgG plasma",
    "Cycling plasma",
]
forest(
    a,
    h.loc[keys],
    [
        "T cells",
        "Cyto. T",
        "Mono/Mac",
        "C1Q Mac",
        "IFN mono.",
        "Fibroblasts",
        "Inflam. fib.",
        "IgA plasma",
        "IgG plasma",
        "Cycling",
    ],
    [
        LINE[k]
        for k in [
            "T",
            "T",
            "MonoMac",
            "MonoMac",
            "MonoMac",
            "Fibroblast",
            "Fibroblast",
            "Plasma",
            "Plasma",
            "Plasma",
        ]
    ],
    (-20, 36),
    "Follow-up (pp)",
    [-15, 0, 15, 30],
)
u = pd.read_pickle(Q / "paired_t.pkl")
v = data("Tgap").query('signal=="Residency vs T17"')
for j, (arm, title, col) in enumerate(
    zip(grp, ["Gut I–I (n = 19)", "Gut I–N (n = 16)", "Gut N–N (n = 15)", "Skin (n = 9)"], colors)
):
    a = p.panel("DEFG"[j], (45.75 * j, 78, 45.75, 51), title, (9 if j else 12, 9, 6, 10))
    ar = u["278330" if j == 3 else "282122", "Observed"]
    d = ar[ar.arm == arm].groupby("donor")[["T17", "Residency"]].mean()
    a.axhline(0, ls=":", c="k", lw=0.65, zorder=0)
    for row in d.values:
        a.plot([0, 1], row, c=col, alpha=0.5, lw=0.7, marker="o", ms=2.6)
    a.plot([0, 1], d.mean(), lw=1.6, c="k", marker="D", ms=3.5)
    a.set(
        ylim=(-2.8, 2.3),
        xlim=(-0.26, 1.30),
        xticks=[0, 1],
        xticklabels=["T17", "Residency"],
        yticks=[-2, -1, 0, 1],
    )
    if not j:
        a.set_ylabel("RNA change")
    val = v.query('weighting=="Observed" and arm==@arm').q.item()
    a.text(0.48, 0.99, f"q = {val:.3f}", ha="center", va="top", transform=a.transAxes)
a = p.panel("H", (0, 129, 56, 57), "Matched T cells", (18, 9, 4, 12))
w = data("equalized").query('matching=="Subtypes" and response=="Gap"').set_index("history")
u = (
    data("resolution")
    .query('analysis=="By diagnosis" and outcome=="IN"')
    .set_index("baseline_model")
)
z = pd.concat([w.loc[["II", "NN", "IN"]], u.loc[["UC", "CD"]], w.loc[["Skin"]]])
forest(
    a,
    z,
    ["I–I", "N–N", "I–N", "I–N UC", "I–N CD", "Skin"],
    [RED, BLUE, TEAL, TEAL, TEAL, PURPLE],
    (-0.9, 2.15),
    "Δ residency − Δ T17",
    [0, 1, 2],
)
a.axhline(1.5, lw=0.5, c="k")
a.axhline(4.5, lw=0.5, c="k")
a = p.panel("I", (56, 129, 64, 57), "I–N versus I–I", (19, 9, 3, 12))
h = (
    data("contrast")
    .query('time=="Change" and contrast=="IN vs II" and measure=="Expression"')
    .set_index("response")
)
forest(
    a,
    h.loc[
        [
            "Epithelial Barrier",
            "Epithelial IFN",
            "MonoMac Chemokine",
            "MonoMac IFN",
            "T T17",
            "T Residency",
            "Plasma IgG",
        ]
    ],
    ["Epi. stress", "Epi. IFN", "M/M CXCL", "M/M IFN", "T17", "Residency", "IgG"],
    [LINE[k] for k in ["Epithelial", "Epithelial", "MonoMac", "MonoMac", "T", "T", "Plasma"]],
    (-6, 3),
    "Difference in change",
    [-6, -4, -2, 0, 2],
)
a = p.panel("J", (120, 129, 63, 57), "T cell and tissue RNA", (20, 9, 4, 12))
h = data("resolution").query('analysis=="T cell shift"')
forest(
    a,
    h,
    ["M/M CXCL", "M/M S100", "Epi. stress", "Epi. IFN", "Fib. inflam.", "Fib. IFN", "IgG", "IgA"],
    [
        LINE[k]
        for k in [
            "MonoMac",
            "MonoMac",
            "Epithelial",
            "Epithelial",
            "Fibroblast",
            "Fibroblast",
            "Plasma",
            "Plasma",
        ]
    ],
    (-3, 1),
    "Adjusted slope",
    [-3, -2, -1, 0, 1],
)
for j, (response, title, g, lim) in enumerate(
    [
        ("MonoMac Chemokine", "Myeloid CXCL9/10", "IN", (-0.8, 0.24)),
        ("T T17", "Gut T17", "IN", (-1.4, 0.55)),
        ("T Residency", "Skin T cell residency", "Skin", (-1.15, 0.57)),
    ]
):
    a = p.panel("KLM"[j], (61 * j, 187, 61, 56), title, (21, 11, 4, 13))
    h = data("partition").query("response==@response and arm==@g")
    forest(a, h, ["Fraction", "Expression", "Total"], [BLUE, RED, PURPLE], lim, "Change (CP10k)")
finish = p.save()
print(qa_pdf.audit("S51", HERE / "output")[0][:20])
