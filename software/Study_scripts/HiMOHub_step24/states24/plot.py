from himofig import *
import qa_pdf
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.ticker import MaxNLocator

D = HERE / "states24"
Q = D / "private"
O = D / "public"


def rd(k):
    return pd.read_table(O / ("State24_" + k + ".tsv"))


u = rd("catalog").query("status=='Eligible'").set_index("cluster")
cs = u.index.tolist()


def name(c):
    z = u.loc[c]
    desc = {
        "Endothelial": "EC",
        "Epithelial": "Epi",
        "Fibroblast": "Fib",
        "MonoMac": "My",
        "Plasma": "PC",
    }
    return (
        z["name"].split("+")[0]
        + " "
        + desc.get(z.lineage, z.lineage)
        + (" " + str(int(c.split(".")[1])) if c.startswith(("Fibroblast", "Plasma")) else "")
    )


labels = [name(c) for c in cs]
colors = [LINE[u.loc[c, "lineage"]] for c in cs]
p = Page("S61", 245)


def f(a, t, lab, cl, xlabel, eq=False, top=False):
    a.axvline(0, color="black", ls=":", lw=0.6)
    if eq:
        a.axvspan(-np.log2(1.25), np.log2(1.25), facecolor="#dbece9")
    for j, v in enumerate(t.itertuples()):
        c = cl[j]
        sig = (v.q_equiv if eq else v.q) < 0.05
        a.plot([v.lo, v.hi], [j, j], c=c, lw=1.1)
        a.plot(v.beta, j, "o", ms=4.1, mec=c, mfc=c if sig else "white")
    a.set_yticks(range(len(t)), lab)
    a.set_ylim(len(t) - 0.5, -0.5)
    a.tick_params(axis="y", length=0)
    if top:
        for j in [1, 3, 5, 7, 9, 13]:
            a.axhline(j + 0.5, lw=0.36, c="#d7dce1", zorder=-1)
    a.spines["left"].set_visible(False)
    a.set_xlabel(xlabel)
    a.xaxis.set_major_locator(MaxNLocator(nbins=4))


t = rd("trajectories")
m = rd("matched")
a = p.panel("A", (0, 0, 82, 112), "Intestinal cell subsets", (35, 17, 4, 14))
f(
    a,
    rd("composition").query("endpoint=='Change'").set_index("cluster").loc[cs],
    labels,
    colors,
    "Lineage share (pp)",
    top=True,
)
a.text(0.5, 1.04, "Change within I–N sites", transform=a.transAxes, ha="center")
a = p.panel("B", (82, 0, 45, 112), "Inflammatory RNA", (3, 17, 3, 14))


def matrix(k):
    return (
        t.pivot(index="cluster", columns="score", values=k)
        .loc[cs, ["CXCL9/10", "Interferon", "Inflammatory mediators"]]
        .values
    )


cmap = LinearSegmentedColormap.from_list("Changes", [BLUE, "#99bedb", "white", "#efaa91", RED])
cmap.set_bad("#E6EAEB")
im = a.imshow(
    matrix("beta"), aspect="auto", cmap=cmap, vmin=-1.5, vmax=1.5, interpolation="nearest"
)
i, j = np.where(matrix("q") < 0.05)
a.scatter(j, i, c="black", s=7)
i, j = np.where(np.isnan(matrix("beta")))
a.scatter(j, i, c="black", marker="x", s=9, lw=0.65)
a.tick_params(length=0)
a.set_yticks([])
a.set_xticks(range(3), ["CXCL9\nCXCL10", "IFN", "Inflam."])
a.xaxis.tick_top()
a.spines[:].set_visible(False)
for j in [1, 3, 5, 7, 9, 13]:
    a.axhline(j + 0.5, lw=1, c="white")
b = p.sub((89, 101, 30, 2.5))
p.fig.colorbar(im, cax=b, orientation="horizontal", ticks=[-1.5, 0, 1.5])
a = p.panel("C", (127, 0, 56, 112), "Annotation markers", (5, 17, 4, 14))
f(
    a,
    t[t.score.eq("Annotation markers")].set_index("cluster").loc[cs],
    [""] * len(cs),
    colors,
    "Change (log2)",
    True,
    True,
)
a.text(0.5, 1.04, "Equivalence within ±0.32", transform=a.transAxes, ha="center")
g = pd.read_pickle(Q / "matched.pkl")
for i, (c, lo, hi, title, keys) in enumerate(
    [
        (
            "Endothelial.02",
            "CXCL9/10",
            "Vascular junctions",
            "CA4+ capillary EC",
            ["CXCL", "Junction"],
        ),
        (
            "Endothelial.09",
            "CXCL9/10",
            "Vascular junctions",
            "SELP+ venous EC",
            ["CXCL", "Junction"],
        ),
        (
            "Epithelial.10",
            "Barrier stress",
            "Epithelial junctions",
            "MUC2+ goblet",
            ["Stress", "Junction"],
        ),
        (
            "Fibroblast.11",
            "Inflammatory mediators",
            "Niche support",
            "WNT2B+ Fib 11",
            ["Inflam.", "Niche"],
        ),
    ]
):
    z = g[c]
    w = z[z.history.eq("IN")].groupby("donor")[[lo, hi]].mean()
    a = p.panel("DEFG"[i], (45.75 * i, 112, 45.75, 55), title, (12 if i == 0 else 8, 13, 5, 9))
    col = LINE[u.loc[c, "lineage"]]
    a.axhline(0, ls=":", lw=0.65, color="black")
    for y in w.to_numpy():
        a.plot([0, 1], y, "o-", lw=0.8, c=col, alpha=0.75, ms=3)
    a.plot([0, 1], w.mean().values, "D-", c="black", lw=1.1, ms=4)
    a.set_xticks([0, 1], keys)
    a.set_xlim(-0.23, 1.28)
    a.yaxis.set_major_locator(MaxNLocator(4))
    q = m[(m.comparison == "Change") & (m.cluster == c) & (m.second == lo)].q.item()
    a.text(
        0.47,
        1.05,
        ("q < 0.001" if q < 0.001 else f"q = {q:.3f}"),
        ha="center",
        transform=a.transAxes,
    )
    if not i:
        a.set_ylabel("RNA change")


def glab(t):
    return [
        name(c) + (" · A" if s == "Adhesion" else " · C" if c.startswith("Endothelial") else "")
        for c, s in zip(t.cluster, t.second)
    ]


for i, (comp, title) in enumerate(
    [
        ("Change", "Functional gaps within I–N sites"),
        ("IN vs II", "Gaps relative to persistent lesions"),
    ]
):
    a = p.panel("HI"[i], (i * 91.5, 167, 91.5, 78), title, (34, 10, 5, 12))
    z = m[m.comparison == comp]
    f(
        a,
        z,
        glab(z),
        [LINE[u.loc[c, "lineage"]] for c in z.cluster],
        "Difference in changes (log2)" if not i else "Adjusted difference (log2)",
    )
p.save()
print(qa_pdf.audit(p.name, HERE / "output")[0][:18])
