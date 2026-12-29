"""Publication panel F10. Run from ProgramCatalog after sourcing env.sh."""

from himofig import *
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Rectangle
from triad import wd, read, independent, ieg, cyt, tr, cats


def table(n):
    return read(wd / f"{n}.tsv")


def bar(p, box, m, ticks, label):
    c = p.fig.colorbar(m, cax=p.sub(box), ticks=ticks, orientation="horizontal")
    c.outline.set_visible(False)
    c.ax.tick_params(size=1.5, pad=1)
    c.ax.text(-0.12, 0.5, label, va="center", ha="right", transform=c.ax.transAxes)


def code(l):
    return {"MonoMac": "M", "Epithelial": "E", "Plasma": "Pl", "DC": "DC"}.get(l, l)


def pair(l, r):
    return code(l) + "–" + code(r)


def hide(a):
    a.tick_params(length=0)
    [s.set_visible(False) for s in a.spines.values()]


p = Page("F10", 243)
p0 = p.panel
hot = LinearSegmentedColormap.from_list("a", ["#f5f7fa", "#9ccfd7", BLUE, "#423471"])
warm = LinearSegmentedColormap.from_list("b", ["#fff8e8", "#fcce9d", "#ed8668", "#b13459"])
d = table("meta")
d = d[d["mode"] == "cell"].copy()
d["pair"] = [pair(l, r) for l, r in zip(d.left, d.right)]
s = d[d.q < 0.05]
keys = s.groupby("signature").size().sort_values(ascending=False).index
ps = ["B–T", "B–M", "B–NK", "M–NK", "M–T", "NK–T", "E–T", "E–M", "DC–M"]
a = p0("A", (0, 0, 91, 67), "Cross-lineage coordination", (31, 9, 3, 17))
z = d.pivot(index="signature", columns="pair", values="mean").reindex(index=keys, columns=ps)
m = a.imshow(z, aspect="auto", cmap=hot, vmin=0, vmax=0.65)
a.set_xticks(range(len(ps)), ps, rotation=45, ha="right", rotation_mode="anchor")
a.set_yticks(range(len(keys)), cats.loc[keys, "short"])
hide(a)
for r in s.itertuples():
    i = list(keys).index(r.signature)
    j = ps.index(r.pair)
    a.scatter(j, i, c="white", edgecolors="k", s=16, lw=0.45)
bar(p, (50, 60, 36, 1.9), m, [0, 0.3, 0.6], "Partial r")
for j, key in enumerate(["PF001", "PF004"]):
    x0 = 91 + j * 46
    a = p0("BC"[j], (x0, 0, 46, 67), cats.loc[key, "short"], (1, 9, 1, 3))
    nodes = {
        "Epithelial": (0.15, 0.82),
        "DC": (0.84, 0.82),
        "MonoMac": (0.78, 0.55),
        "T": (0.21, 0.55),
        "B": (0.21, 0.22),
        "NK": (0.78, 0.22),
    }
    cols = [TEAL, BLUE]
    for r in s[s.signature == key].itertuples():
        a.plot(
            *zip(nodes[r.left], nodes[r.right]),
            color=cols[j],
            lw=1 + 6 * (r.mean - 0.3),
            alpha=0.92,
        )
    for l, (u, v) in nodes.items():
        a.scatter(
            u,
            v,
            s=346,
            c=LINE[l]
            if l in set(s[s.signature == key].left) | set(s[s.signature == key].right)
            else "white",
            lw=0.65,
            edgecolor="black",
            zorder=4,
        )
        a.text(u, v, code(l), ha="center", va="center", weight="bold", zorder=5)
    a.text(0.5, 0.984, "CXCL8, EGR1" if j == 0 else "IFI44L, IFIT3", ha="center", va="top")
    a.text(0.5, 0.032, "BH q < 0.05", ha="center", va="bottom")
    a.set(xlim=(0, 1), ylim=(0, 1))
    a.axis("off")
a = p0("D", (0, 68, 77, 59), "Epithelial, myeloid and T cells", (30, 9, 3, 11))
v = table("mean_coordination").query("q<.05").sort_values("r")
for j, r in enumerate(v.itertuples()):
    c = RED if r.signature == "PF001" else BLUE
    a.plot([r.lo, r.hi], [j, j], c=c)
    a.scatter(r.r, j, c=c, s=21)
    a.text(0.87, j, format(r.q, ".3f"), ha="right", va="center")
a.text(0.87, 7.89, "q", weight="bold", ha="right", va="center")
a.set_yticks(range(len(v)), cats.loc[v.signature, "short"])
a.tick_params(axis="y", length=0)
a.set(xlim=(0, 0.89), ylim=(-0.5, 8.28), xticks=[0, 0.2, 0.4, 0.6], xlabel="Mean partial r")
a.spines["bottom"].set_bounds(0, 0.6)
a = p0("E", (77, 68, 54, 59), "Early response", (23, 12, 2, 16))
u = independent("triple_source", ["signature", "left", "right"])
u = u[u.signature == "PF001"].copy()
u["pair"] = [pair(l, r) for l, r in zip(u.left, u.right)]
h = u.drop_duplicates("source").sort_values(["tissue", "n"], ascending=[True, False])
z = u.pivot(index="source", columns="pair", values="mean_r").reindex(
    index=h.source, columns=["E–M", "E–T", "M–T"]
)
m = a.imshow(z, aspect="auto", cmap=hot, vmin=0, vmax=0.65)
hide(a)
a.set_xticks([0, 1, 2], z.columns)
a.xaxis.tick_top()
a.set_yticks(range(5), ["Ileum 243", "Ileum 36", "Intestine 36", "Lung 66", "Lung 51"])
assert list(h.n) == [243, 36, 36, 66, 51]
bar(p, (100, 117, 25, 2), m, [0, 0.3, 0.6], "Partial r")
a.text(1, 5.00, "q = 0.0051", ha="center", va="center")
a = p0("F", (131, 68, 52, 59), "Early response", (13, 11, 4, 12))
z = table("residuals")
z = z[z.covariates.eq("Stress and IFN")].merge(h[["project", "tissue"]])
assert len(z) == 432
for lab, col in [("Gut", TEAL), ("Lung", PURPLE)]:
    b = z[z.tissue.eq("lung") == (lab == "Lung")]
    a.scatter(b.Epithelial1, b.MonoMac2, c=col, s=7, alpha=0.58, edgecolors="none", label=lab)
b0, b1 = np.polyfit(z.Epithelial1, z.MonoMac2, 1)
a.plot([-2.5, 2.5], [b1 - 2.5 * b0, b1 + 2.5 * b0], c="k")
a.set(xticks=[-2, 0, 2], yticks=[-2, 0, 2], ylabel="Myeloid score", xlabel="Epithelial score")
a.legend(
    ncol=2,
    loc="upper center",
    bbox_to_anchor=(0.5, 1.17),
    columnspacing=0.5,
    handletextpad=0.05,
    handlelength=0.8,
)
a = p0("G", (0, 128, 183, 45), "Immediate early inflammatory response", (23, 15, 2, 15))
y = table("balanced_gene_mean").set_index("gene").loc[ieg + cyt, tr].T
m = a.imshow(y, aspect="auto", cmap=warm, vmin=0, vmax=10)
hide(a)
a.set_yticks([0, 1, 2], ["Epithelial", "Myeloid", "T cells"])
a.set_xticks(range(len(y.columns)), y.columns, rotation=55, ha="right", rotation_mode="anchor")
for (l, r), title, c in zip(
    [(0, 8), (9, 22)], ["Early transcription factors", "Cytokines and chemokines"], [TEAL, PURPLE]
):
    a.plot([l - 0.4, r + 0.4], [-0.72, -0.72], c=c, lw=2, clip_on=False)
    a.text((l + r) / 2, -1.08, title, va="bottom", ha="center")
bar(p, (146, 129, 30, 1.8), m, [0, 5, 10], "Mean log2(CPM + 1)")
a = p0("H", (0, 174, 80, 69), "Coupling by functional group", (13, 10, 2, 11))
z = table("components").query('covariates=="Stress and IFN" and category!="Early response"')
ys = []
labels = []
for j, (cat, title, c) in enumerate(
    [("Early TF", "Transcription factors", TEAL), ("Cytokine", "Cytokines", PURPLE)]
):
    a.text(0.02, 7.28 - 4 * j, title, weight="bold", va="center")
    for i, r in enumerate(z[z.category == cat].sort_values(["left", "right"]).itertuples()):
        y = 6.25 - 4 * j - i
        ys.append(y)
        labels.append(pair(r.left, r.right))
        a.plot([r.lo, r.hi], [y, y], c=c, lw=1.4)
        a.scatter(r.r, y, s=30, c=c)
        a.text(0.961, y, format(r.q, ".3f"), ha="right", va="center")
a.text(0.961, 7.28, "q", ha="right", va="center", weight="bold")
a.set(xlim=(0, 0.99), ylim=(-0.42, 7.7), xticks=[0, 0.2, 0.4, 0.6], xlabel="Partial r")
a.set_yticks(ys, labels)
a.tick_params(axis="y", length=0)
a.spines["bottom"].set_bounds(0, 0.7)
a = p0("I", (80, 174, 50, 69), "Paired sources", (13, 11, 4, 12))
z = table("arm_contrast_sources").query('covariates=="Stress and IFN"')
for r in z.itertuples():
    c = PURPLE if r.tissue == "lung" else TEAL
    a.plot([0, 1], [r.cross, r.same], "-o", color=c, markersize=4)
a.set_xticks([0, 1], ["Across", "Within"])
a.set(
    xlim=(-0.35, 1.35),
    ylim=(0, 0.41),
    yticks=[0, 0.1, 0.2, 0.3, 0.4],
    ylabel="Mean partial r",
    xlabel="Functional groups",
)
a.text(0.5, 0.389, "q = 0.0017", ha="center", va="center")
a = p0("J", (130, 174, 53, 69), "Gene permutation", (15, 11, 4, 12))
d = table("gene_null").delta
a.hist(d.iloc[1:], bins=32, weights=np.repeat(100 / (len(d) - 1), len(d) - 1), color=BLUE, lw=0)
a.axvline(d.iloc[0], ymax=0.82, c=RED, lw=1.65)
a.set(
    xticks=[-0.1, 0, 0.1, 0.2],
    xlim=(-0.12, 0.236),
    ylabel="Permutations (%)",
    xlabel="Difference in r",
)
a.text(0.98, 0.99, "P = 0.0001", ha="right", va="top", transform=a.transAxes)
p.save()
