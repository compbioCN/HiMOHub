"""Rebuild Supplementary Fig. 35 using the release source workbook.
Set ARIAL_DIR to the folder containing ARIAL.TTF and ARIALBD.TTF.
Usage: python SupFig35_draw.py SupFig35.xlsx SupFig35.pdf
"""

import sys, os
from pathlib import Path
import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt, matplotlib.patches as P
from matplotlib.colors import LinearSegmentedColormap as CM, to_rgb
from matplotlib import font_manager as fm
import numpy as np, pandas as pd, openpyxl
from scipy.stats import spearmanr

book = Path(sys.argv[1] if len(sys.argv) > 1 else "SupFig35.xlsx")
dest = Path(sys.argv[2] if len(sys.argv) > 2 else "SupFig35.pdf")
wb = openpyxl.load_workbook(book, read_only=True, data_only=True)


def load(name):
    it = wb[name].values
    return pd.DataFrame(it, columns=next(it))


fonts = Path(os.environ["ARIAL_DIR"])
for f, w in zip(["ARIAL.TTF", "ARIALBD.TTF"], ["normal", "bold"]):
    fm.fontManager.addfont(str(fonts / f))
    assert fm.FontProperties(fname=str(fonts / f)).get_name() == "Arial"
    assert (
        Path(
            fm.findfont(fm.FontProperties(family="Arial", weight=w), fallback_to_default=False)
        ).name.upper()
        == f
    )
mpl.rcParams.update(
    {
        "font.family": "Arial",
        "font.size": 9,
        "pdf.fonttype": 42,
        "text.color": "black",
        "svg.fonttype": "none",
        "axes.unicode_minus": True,
    }
)
blue, red, green, teal, gold, plum, navy = (
    "#276D9F",
    "#E05F48",
    "#86A667",
    "#60A897",
    "#F5BC6E",
    "#726BAE",
    "#204964",
)
light = "#CFDDE7"
W, H = 518.74, 700
fig = plt.figure(figsize=(W / 72, H / 72))
ax = fig.add_axes([0, 0, 1, 1], xlim=(0, W), ylim=(H, 0))
ax.axis("off")


def txt(x, y, s, b=False, z=9, a="left", rot=0, **kw):
    return ax.text(
        x,
        y,
        s,
        va="center",
        ha=a,
        fontsize=z,
        fontweight="bold" if b else "normal",
        rotation=rot,
        zorder=10,
        color="black",
        **kw,
    )


def line(xx, yy, c=navy, w=1, **kw):
    ax.plot(xx, yy, color=c, lw=w, solid_capstyle="round", **kw)


def rect(x, y, w, h, fc, ec="none", r=0, z=1):
    item = P.FancyBboxPatch(
        (x, y),
        w,
        h,
        boxstyle=f"round,pad=0,rounding_size={r}",
        facecolor=fc,
        edgecolor=ec,
        lw=0.65,
        zorder=z,
    )
    ax.add_patch(item)


def circ(x, y, r, c, e="none", z=4):
    ax.add_patch(P.Circle((x, y), r, facecolor=c, edgecolor=e, lw=0.8, zorder=z))


def arrow(x, y, u, v, c=navy):
    ax.add_patch(
        P.FancyArrowPatch(
            (x, y),
            (u, v),
            shrinkA=0,
            shrinkB=0,
            color=c,
            mutation_scale=8,
            arrowstyle="-|>",
            lw=0.85,
        )
    )


def section(label, x, y, name):
    txt(x + 1, y + 8, label, True, 14)
    txt(x + 18, y + 8, name, True, 10)


def scale(x, y, w, h, palette):
    ax.imshow(
        np.linspace(0, 1, 300)[None, :],
        cmap=palette,
        aspect="auto",
        extent=(x, x + w, y + h, y),
        zorder=3,
    )


survey = load("Survey")
org = load("Systems")
a = load("Portal")
n = int(a.records.sum())
assert n == 2998 and len(survey) == 24 and org.diseases.sum() == 59
section("A", 0, 0, "HiMOHub study browser")
txt(517, 8, "59 diseases   ·   2,992 projects   ·   2,998 records", True, 10, "right")
heat = CM.from_list("o", ["#F0F4F7", "#C2E5DE", "#74C4B8", "#308FAD", "#24588C", "#303573"])
maxN = survey[org.system].values.max()
txt(4, 29, "Records per system", True)
scale(6, 39, 99, 7, heat)
for num in [0, 2, 10, 50, maxN]:
    x = 6 + 99 * np.log1p(num) / np.log1p(maxN)
    line([x, x], [46.5, 49], "k", 0.5)
    txt(x, 55, str(num), a="center")
x0 = 121.5
cw = 16.35
for j, (sysname, nd) in enumerate(org.values):
    txt(
        x0 + j * cw + cw * 0.5 - 2,
        79,
        str(sysname) + " (" + str(nd) + ")",
        rot=55,
        rotation_mode="anchor",
    )
first = int(a.matrix_or_map.sum())
second = int(a.result_only.sum())
rect(299, 31, 216, 7, plum)
rect(299, 31, 216 * first / n, 7, blue)
for x, c, l in [
    (299, blue, f"{first:,} with a matrix or map"),
    (440, plum, f"{second} results only"),
]:
    rect(x, 44, 6, 6, c)
    txt(x + 9, 47, l)
txt(3, 80, "24 assays", True, 9.5)
txt(116, 80, "Total", True, 9.5, "right")
txt(275, 80, "Analyses available by study", True, 9.5)
groups = {0: plum, 6: "#319487", 8: "#E05F48", 14: blue, 17: "#6488B9", 20: "#EA945A", 22: green}
y = 87
for i, row in survey.iterrows():
    if i in groups:
        color = groups[i]
        if i:
            y += 1.8
    hh = 10.65 if row.secondary is None else 21.3
    yy = y + hh / 2
    rect(1, y, 2.7, hh, color)
    txt(7, yy, row.label)
    txt(116, yy, f"{row.records:,}", True, 9, "right")
    for j, sysname in enumerate(org.system):
        r = heat(np.log1p(row[sysname]) / np.log1p(maxN))
        rect(x0 + j * cw, y + 0.32, cw - 0.75, hh - 0.64, r)
    txt(275, y + 5.32, row.action)
    if row.secondary:
        txt(275, y + 15.97, row.secondary)
    y += hh
print("Study browser end", y)
line([1, 517], [y + 4] * 2, light, 0.7)
cl = load("Clusters")
bg = load("Atlas sample")
q = load("Projection")
cs = cl.set_index("type").color.to_dict()


def transform(x, y, w, h):
    lo = bg[["x", "y"]].min().values
    hi = bg[["x", "y"]].max().values
    k = min(w / (hi[0] - lo[0]), h / (hi[1] - lo[1]))
    return lambda t: (
        x + w / 2 + (t.x - (lo[0] + hi[0]) / 2) * k,
        y + h / 2 - (t.y - (lo[1] + hi[1]) / 2) * k,
    )


section("B", 0, 385, "Map uploaded cells")
txt(3, 408, "H5AD, h5Seurat or 10x")
txt(3, 420, "Similarity by class · 22 diseases")
f = transform(4, 426, 142, 88)
ax.scatter(*f(bg), s=0.95, c="#D6DEE8", lw=0, rasterized=True, zorder=2)
for k, u in q.groupby("status"):
    ax.scatter(
        *f(u),
        s=12,
        edgecolors=u.type.map(cs),
        c=u.type.map(cs) if k == "Matched" else "white",
        lw=0.92,
        zorder=4,
    )
nm = q.status.eq("Matched").sum()
circ(6, 525, 3, navy, navy)
txt(13, 525, f"{nm} matched")
circ(75, 525, 3, "white", navy)
txt(82, 525, f"{len(q) - nm} uncertain")
section("C", 156, 385, "85 programs per cell")
sk = load("Score key")
nms = sk.label.to_list()
scores = load("Programs").set_index("id")
v = scores[sk.program.to_list()].values.T
order = q.set_index("id", drop=False).index.get_indexer(scores.index)
assert (order >= 0).all() and len(scores.columns) == 85
palette = CM.from_list("hot", ["#F1F6F9", "#91C8D2", "#3473A0", "#653A85"])
x0 = 207.5
cw = 1.095
for j, ii in enumerate(order):
    rect(x0 + cw * j, 415, cw, 6, cs[q.type[ii]])
for n in [0, 47, 79, 120]:
    line([x0 + n * cw] * 2, [414, 422], "white", 0.6)
assert set(q.iloc[order[:47]].type) == {"T cells"} and set(q.iloc[order[47:79]].type) == {
    "Fibroblasts"
}
txt(x0 + 24, 408, "T cells", a="center")
txt(x0 + 68, 408, "Fib.", a="center")
txt(x0 + 109, 408, "Other", a="center")
vm = np.ceil(v.max() * 10) / 10
ax.imshow(
    v,
    vmin=0,
    vmax=vm,
    cmap=palette,
    extent=[x0, x0 + 120 * cw, 509, 423],
    aspect="auto",
    interpolation="none",
)
for i, l in enumerate(nms):
    txt(x0 - 4, 423 + (i + 0.5) * 10.75, l, a="right")
txt(161, 525, "Mean log RNA")
scale(239, 522, 78, 6, palette)
txt(234, 525, "0", a="right")
txt(321, 525, f"{vm:g}")
section("D", 348, 385, "Internal label agreement")
ag = load("Agreement").set_index(["modality", "level"])
for j, (lab, c) in enumerate([("Cells", teal), ("Nuclei", plum)]):
    circ(359 + j * 65, 408, 3, c)
    txt(366 + j * 65, 408, lab)
for i, name in enumerate(["Class", "Subtype", "Cluster"]):
    y = 431 + 32 * i
    txt(352, y, name)
    for j, c in enumerate([teal, plum]):
        r = ag.at[(["cell", "nucleus"][j], ["sameType", "sameName", "sameCluster"][i]), "fraction"]
        yy = y - 6 + j * 12
        rect(393, yy - 4, 90, 8, "#EEF3F7")
        rect(393, yy - 4, 90 * r, 8, c)
        txt(516, yy, f"{100 * r:.1f}%", a="right")
txt(352, 525, "33,088 profiles   ·   240 sources")
line([1, 517], [536, 536], light, 0.7)
section("E", 0, 540, "In-browser analysis")
txt(3, 563, "CSV or TSV matrices   ·   8 input types")
gp = load("Proteins")
cor = spearmanr(gp.TNF, gp["IFN-gamma"])
for i, (name, c) in enumerate([("CD (134)", red), ("Non-IBD (34)", blue)]):
    circ(28 + 64 * i, 578, 3, c)
    txt(35 + i * 64, 578, name)
axs = fig.add_axes([33 / W, (H - 669) / H, 140 / W, 81 / H])
axs.scatter(
    gp.TNF,
    gp["IFN-gamma"],
    s=9,
    lw=0.2,
    edgecolors="white",
    alpha=0.85,
    c=np.where(gp.group == "non-IBD", blue, red),
)
axs.set_xlabel("TNF (NPX)", fontsize=10, labelpad=0)
axs.set_ylabel("IFNγ (NPX)", fontsize=10, labelpad=1)
axs.spines[["right", "top"]].set_visible(False)
axs.tick_params(pad=1, length=2)
axs.text(0.69, 0.99, "ρ = %.2f" % cor.statistic, transform=axs.transAxes, va="top")
section("F", 188, 540, "HiMOAgent")
txt(517, 548, "One model with four roles", a="right")
# Distinguish the user's request from the workflow and the returned estimate.
rect(190, 558, 327, 21, "#E8F2F9", r=3)
txt(196, 568.5, "Query", True)
txt(231, 568.5, "Recalculate S100 coordination without GSE163314.")
rect(191, 596, 61, 26, "#E5F2EE", teal, 3)
txt(221.5, 609, "Supervisor", True, a="center")
for k, (c, title, fn) in enumerate(
    [
        (plum, "Research", "Study references"),
        (blue, "Atlas", "Gene sets"),
        (red, "Analysis", "Recalculation"),
    ]
):
    x = [268, 357, 433][k]
    w = [83, 70, 83][k]
    rect(x, 595, w, 28, (*to_rgb(c), 0.09), c, 3)
    txt(x + w / 2, 603, title, True, a="center")
    txt(x + w / 2, 615, fn, a="center")
    arrow(x + w / 2, 586, x + w / 2, 594)
line([221.5, 221.5, 474.5], [595, 586, 586], navy, 0.85)
rect(190, 629, 327, 20, "#ECF6F2", r=3)
txt(196, 639, "Result", True)
txt(231, 639, "The mean correlation remained positive after exclusion.")
res = load("Recalculation")


def x(v):
    return 285 + v * 405


for j, l in enumerate(["All sources (13)", "Retained (12)"]):
    r = res.iloc[j]
    y = 660 + j * 15
    txt(193, y, l)
    line([x(r.low), x(r.high)], [y] * 2, [plum, teal][j], 1.5)
    for l2 in [r.low, r.high]:
        line([x(l2), x(l2)], [y - 2.5, y + 2.5], [plum, teal][j], 1)
    circ(x(r["mean"]), y, 3.5, [plum, teal][j], "white")
    txt(435, y, f"{r['mean']:.3f}", True)
    txt(465, y, f"q = {r.q:.3f}")
line([x(0), x(0.34)], [684] * 2, "k", 0.65)
for v in [0, 0.1, 0.2, 0.3]:
    line([x(v)] * 2, [684, 686.5], "k", 0.65)
    txt(x(v), 693, f"{v:g}", a="center")
txt(435, 693, "Mean r (95% CI)")
fig.canvas.draw()
renderer = fig.canvas.get_renderer()
els = [(str(t.get_text()), t.get_window_extent(renderer)) for t in ax.texts if t.get_text()]
for j, (s, box) in enumerate(els):
    if min(box.xmin, box.ymin) < -1 or box.xmax > fig.bbox.xmax + 1 or box.ymax > fig.bbox.ymax + 1:
        print("edge", s)
    for t, b in els[:j]:
        if (
            box.overlaps(b)
            and not any(k in map(str, org.system) for k in (s, t))
            and "(" not in s
            and "(" not in t
        ):
            if (
                min(box.xmax, b.xmax) - max(box.xmin, b.xmin) > 1.5
                and min(box.ymax, b.ymax) - max(box.ymin, b.ymin) > 1.5
            ):
                print("overlap", s, t)
fig.savefig(dest, dpi=600)
plt.close(fig)
