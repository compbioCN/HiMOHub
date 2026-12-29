"""Composite with donor-level contrasts and matched-gene transfer to spatial cells."""

from himofig import *
from grid import targets, title, D
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D
import qa_pdf


def read(f):
    return pd.read_table(D / (f + ".tsv"))


pal = LinearSegmentedColormap.from_list("div", [BLUE, "#8DB9D5", "#FCFAF1", "#F8B692", RED])
p = Page("F5", 247)


def txt(x, y, t, **k):
    p.fig.text(x / 183, 1 - y / 247, t, va="center", **k)


def key(x, y, colors, names, dx=15):
    for i, (co, nm) in enumerate(zip(colors, names)):
        o = p.sub((x + i * dx, y - 1.5, 3, 3))
        o.axis("off")
        o.scatter(0.5, 0.5, s=15, c=co)
        txt(x + i * dx + 3.3, y, nm)


def colbar(x, y, w, t, lim, dig=2):
    a = p.sub((x, y, w, 2.3))
    a.imshow(
        np.linspace(-lim, lim, 256)[None, :], cmap=pal, aspect="auto", extent=(-lim, lim, 0, 1)
    )
    a.axis("off")
    txt(x - 1, y + 1, t + "   −" + f"{lim:.{dig}f}", ha="right")
    txt(x + w + 1, y + 1, f"{lim:.{dig}f}")


def hm(a, y, qq, lim):
    a.imshow(y.values, aspect="auto", vmin=-lim, vmax=lim, cmap=pal, interpolation="nearest")
    a.set_xticks(range(y.shape[1]), y.columns)
    a.set_yticks(range(len(y)), y.index)
    a.tick_params(length=0)
    a.spines[:].set_visible(False)
    for i, j in zip(*np.where(qq.values < 0.05)):
        a.scatter(j, i, s=6, c="black", edgecolor="none")
    for i, j in zip(*np.where(~np.isfinite(y.values))):
        a.plot([j - 0.4, j + 0.4], [i + 0.35, i - 0.35], color="#86969C", lw=0.6)


def line0(a):
    a.axvline(0, color="#808D96", lw=0.7, zorder=-1)


def rowshade(a, idx):
    for i in idx:
        a.axhspan(i - 0.5, i + 0.5, color="#ECF2F7", zorder=-10)


C1 = [PURPLE, TEAL, RED, BLUE]
T = read("GridTests").query("mode=='Adjusted' and test=='adjacent'")
names = [
    "IFN",
    "S100",
    "Early",
    "Vascular",
    "Stress",
    "Complement",
    "Secretion",
    "Matrix",
    "Early + S100",
    "Early + Vascular",
    "Early + Stress",
    "S100 + Vascular",
    "Vascular + IDO1",
    "Epi stress + IDO1",
    "Stress + OSM",
    "Matrix + Stress",
    "Secretion + Matrix",
    "Vascular + Colonic",
]
short = {
    "Vascular + Colonic": "Vasc + colon",
    "Early + Vascular": "Early + vasc",
    "S100 + Vascular": "S100 + vasc",
    "Vascular + IDO1": "Vasc + IDO1",
    "Epi stress + IDO1": "Epi stress + IDO1",
    "Secretion + Matrix": "Secretion + ECM",
    "Complement": "C1Q–matrix",
    "Matrix": "ECM",
    "Matrix + Stress": "ECM + stress",
}
org = ["Skin I", "Skin II", "Gland", "Lung", "Brain", "Synovium", "Affected"]
a = p.panel("A", (0, 0, 80, 76), "Program neighborhoods", (28.6, 13, 2, 6))
y, q = [T.pivot(index="label", columns="cohort", values=k).loc[names, org] for k in ["mean", "q"]]
y.columns = ["S1", "S2", "SG", "Lu", "Br", "Sy", "All"]
y = y.rename(index=short)
hm(a, y, q, 0.10)
a.axhline(7.5, color="white", lw=1.1)
a.axvline(5.5, color="white", lw=1.1)
colbar(29, 8, 24, "Adjacent r", 0.1)
txt(65, 9, "• q < 0.05")
a = p.panel("B", (80, 0, 103, 76), "Lesional versus nonlesional skin", (31, 14, 17, 13))
u = (
    T[(T.cohort == "Skin paired") & (T.q < 0.05)]
    .sort_values("mean", ascending=False)
    .reset_index(drop=True)
)
rowshade(a, range(0, len(u), 2))
line0(a)
for i, r in u.iterrows():
    a.plot([r.lo, r.hi], [i, i], color="black", lw=0.9)
    a.plot([r["mean"]], [i], color="black", marker="D", ms=4)
    for y0, src, col in [(-0.24, "Skin I paired", BLUE), (0.24, "Skin II paired", RED)]:
        a.scatter(
            float(T.loc[(T.cohort == src) & (T.label == r.label), "mean"].iloc[0]),
            i + y0,
            s=13,
            c=col,
        )
    a.text(1.05, i, format(r.q, ".4f"), va="center", transform=a.get_yaxis_transform())
a.text(1.12, -0.88, "q", weight="bold", transform=a.get_yaxis_transform())
a.set(
    xlim=(-0.04, 0.106),
    xticks=[-0.04, 0, 0.04, 0.08],
    yticks=range(len(u)),
    yticklabels=[short.get(k, k) for k in u.label],
    ylim=(len(u) - 0.5, -0.5),
    xlabel="Paired change in adjacent r",
)
a.tick_params(axis="y", length=0)
a.spines["left"].set_visible(False)
key(83, 9, [BLUE, RED], ["S1 (12 pairs)", "S2 (9 pairs)"], 27)
o = p.sub((138, 7.5, 3, 3))
o.axis("off")
o.scatter(0.5, 0.5, s=15, c="black", marker="D")
txt(142, 9, "Pooled (21 pairs)")
# paired maps at full array resolution
a = p.panel("C", (0, 76, 78, 54), "Psoriasis skin", (1, 8, 1, 1))
a.axis("off")
P = read("SkinMap").set_index("group")
mp = [np.load(D / "maps" / (P.loc[i, "sec"] + ".npz")) for i in ["reference", "lesion"]]
l = targets.index(("PF004", "PF004")) * 2
dim = max(np.ptp(m["xy"], axis=0).max() for m in mp) + 2
for i, (m, name) in enumerate(zip(mp, ["Nonlesional", "Lesional"])):
    a = p.sub((0.8 + i * 38.6, 87, 37.5, 35.5))
    z = m["Adjusted"][:, l : l + 2].mean(1)
    x, y = m["xy"].T
    x = x - (x.min() + x.max()) / 2
    y = y - (y.min() + y.max()) / 2
    a.scatter(
        x, y, c=z, vmin=-0.7, vmax=0.7, s=(36 * 2.83 / dim) ** 2 * 0.89, cmap=pal, linewidths=0
    )
    a.set(xlim=(-dim / 2, dim / 2), ylim=(dim / 2, -dim / 2), aspect="equal")
    a.axis("off")
    txt(19 + i * 38.6, 84.8, name, ha="center")
colbar(33, 124, 20, "IFN score", 0.7, 1)
a = p.panel("D", (78, 76, 52, 54), "IFN versus stress", (14.5, 13, 3, 12))
dd = read("skin_donor")
a.axhline(0, c="#8A99A2", lw=0.6)
line0(a)
for dx, co in zip(["PSO", "AD", "LP", "PSA"], C1):
    t = dd[dd.dx == dx]
    a.scatter(t.IFN, t.Stress, s=24, color=co, edgecolor="white", linewidth=0.35, zorder=4)
a.set(
    xlim=(-0.04, 0.32),
    xticks=[0, 0.1, 0.2, 0.3],
    xlabel="Δr, IFN",
    ylabel="Δr, stress",
    yticks=[-0.04, -0.02, 0, 0.02],
)
key(79, 85, C1, ["PsO", "AD", "LP", "PsA"], 12.3)
a = p.panel("E", (130, 76, 53, 54), "Spatial range", (14.5, 13, 3, 12))
w = read("Radii")
for k, col in zip(["Complement", "IFN"], [PURPLE, TEAL]):
    t = w[w.label == k]
    a.errorbar(t.h, t["mean"], yerr=t["sem"], color=col, marker="o", ms=4, capsize=2)
a.set(
    ylim=(0, 0.072),
    xlim=(0.78, 4.22),
    xticks=[1, 2, 3, 4],
    ylabel="Spatial r",
    xlabel="Array spacing",
)
key(132, 85, [PURPLE, TEAL], ["C1Q–matrix", "IFN"], 28)
# transfer to targeted programs
A = read("AtlasTests")
C = read("ColonTests").query("mode=='Local'")
order = ["IFN", "Early", "Stress", "Complement", "S100"]
for j, (letter, title0, left, tab, xlim, xx, clr) in enumerate(
    [
        ("F", "MNP–T, atlas", 0, A, (-0.03, 0.64), [0, 0.3, 0.6], PURPLE),
        ("G", "MNP–T, colon", 61, C[C.pair.eq("MNP–T")], (-0.05, 0.078), [-0.04, 0, 0.04], TEAL),
    ]
):
    a = p.panel(letter, (left, 130, 61, 53), title0, (21, 11, 5, 12.5))
    y0 = tab.set_index("program").loc[order]
    rowshade(a, [0, 2, 4])
    line0(a)
    for i, (k, r) in enumerate(y0.iterrows()):
        a.plot([r.lo, r.hi], [i, i], lw=1, color=clr)
        a.scatter(
            r["mean"], i, s=20, facecolors=clr if r.q < 0.05 else "white", edgecolors=clr, zorder=4
        )
    a.set(
        ylim=(4.6, -0.6),
        yticks=range(5),
        yticklabels=[short.get(k, k) for k in order],
        xlim=xlim,
        xticks=xx,
        xlabel="Donor r" if j == 0 else "Cell neighbor r",
    )
    a.tick_params(axis="y", length=0)
    a.spines["left"].set_visible(False)
    txt(left + 4, 138, ("14–15 sources" if j == 0 else "9 specimens") + "    • q < 0.05")
a = p.panel("H", (122, 130, 61, 53), "Crohn’s colon", (1, 6, 1, 7))
w = read("Field")
ed = read("Edges")
a.axis("off")
xy = w[["x", "y"]].to_numpy()
a.set(aspect="equal")
a.scatter(*xy.T, c="#C7D9E3", s=0.34, lw=0, rasterized=True)
a.add_collection(LineCollection(xy[ed.values], colors="#44486F", lw=0.25, alpha=0.7))
for j, col in enumerate([RED, BLUE]):
    a.scatter(*xy[w.lineage == j].T, s=1.6, color=col, lw=0)
a.margins(0.01)
a.invert_yaxis()
key(130, 179, [RED, BLUE, "#C7D9E3"], ["MNP", "T cells", "Other"], 16)
a = p.panel("I", (0, 183, 74, 64), "Colonic cell pairs", (19.5, 12.5, 1.8, 6))
order2 = [
    "MNP–T",
    "MNP–B",
    "MNP–Epi",
    "MNP–Fib",
    "MNP–Endo",
    "T–B",
    "T–Epi",
    "T–Fib",
    "T–Endo",
    "B–Epi",
    "B–Fib",
    "B–Endo",
    "Epi–Fib",
    "Epi–Endo",
    "Fib–Endo",
]
y, q = [
    C.pivot(index="pair", columns="program", values=k).loc[order2, order] for k in ["mean", "q"]
]
y.columns = ["IFN", "Early", "Stress", "C1Q", "S100"]
hm(a, y, q, 0.05)
colbar(24, 191, 18, "Cell r", 0.05)
txt(53, 192, "• q < 0.05")
v = read("cosmx_pairs").query("mode=='Local' and pair=='MNP–T'")
v = v.pivot(index="specimen", columns="program", values="r")
a = p.panel("J", (74, 183, 54, 64), "MNP–T by sample", (15, 14, 3, 11.5))
a.axhline(0, lw=0.7, c="#8A99A2")
for j, (k, col) in enumerate(zip(["HC", "CD", "UC"], [BLUE, RED, PURPLE])):
    for i, (_, r) in enumerate(v[v.index.str.startswith(k)].iterrows()):
        a.plot(
            np.arange(2) + (i - 1) * 0.055 + (j - 1) * 0.18,
            r[["Early", "IFN"]],
            "-o",
            color=col,
            lw=0.8,
            ms=4,
            markeredgecolor="white",
            markeredgewidth=0.25,
        )
a.set(xticks=[0, 1], xticklabels=["Early", "IFN"], xlim=(-0.42, 1.42), ylabel="Cell neighbor r")
key(77, 192, [BLUE, RED, PURPLE], ["Ctrl", "CD", "UC"], 15)
txt(101, 243, "Early q = 0.020", ha="center")
a = p.panel("K", (128, 183, 55, 64), "Early response", (17, 14, 3, 12))
v = read("AtlasBySource").query("program=='Early'").copy()
v["tissue"] = v.tissue.replace(
    {
        "carotid artery segment": "Carotid",
        "blood": "Blood",
        "ileum": "Ileum",
        "intestine": "Intestine",
        "lung": "Lung",
        "gingiva": "Gingiva",
    }
)
order = ["Lung", "Carotid", "Intestine", "Ileum", "Gingiva", "Blood", "PBMC"]
rowshade(a, [0, 2, 4, 6])
for i, tis in enumerate(order):
    z = v[v.tissue == tis].sort_values("r")
    a.scatter(
        z.r,
        i + (np.arange(len(z)) - (len(z) - 1) / 2) * 0.15,
        s=26,
        color=PURPLE if i < 5 else TEAL,
        edgecolor="white",
        linewidth=0.3,
        zorder=3,
    )
a.tick_params(axis="y", length=0)
a.set(
    xlim=(-0.04, 0.82),
    xticks=[0, 0.4, 0.8],
    yticks=range(7),
    yticklabels=order,
    ylim=(6.55, -0.55),
    xlabel="MNP–T donor r",
)
txt(156, 192, "15 sources, q < 0.001", ha="center")
p.save()
issues, docs, imgs = qa_pdf.audit("F5", p.dir.parent)
for k, x in [("issues", issues), ("files", docs), ("raster", imgs)]:
    pd.DataFrame(x).to_csv(D / ("audit_" + k + ".tsv"), index=False, header=False, sep="\t")
print(len(docs), issues)
