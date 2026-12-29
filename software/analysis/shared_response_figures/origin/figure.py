import os
from analyze import *
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
import os, fitz

F = Path(os.environ["ARIAL_DIR"])
for f in ["ARIAL.TTF", "ARIALBD.TTF"]:
    fm.fontManager.addfont(F / f)
    assert fm.FontProperties(fname=F / f).get_name() == "Arial"
mpl.rcParams.update(
    {
        "font.family": "Arial",
        "font.size": 9,
        "axes.labelsize": 10,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.linewidth": 0.7,
        "xtick.major.width": 0.7,
        "ytick.major.width": 0.7,
        "pdf.fonttype": 42,
        "axes.unicode_minus": True,
    }
)
fig = plt.figure(figsize=(183 / 25.4, 227 / 25.4))
blood = "#276D9F"
tis = "#E05F48"
purple = "#726BAE"
green = "#60A897"


def axis(letter, x, y, w, h):
    ax = fig.add_axes([x, y, w, h])
    fig.text(0.003 if x < 0.5 else 0.507, y + h + 0.024, letter, fontsize=14, fontweight="bold")
    return ax


def clean(ax):
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", length=0)
    ax.axvline(0, c="k", lw=0.55, zorder=-1)


def setx(ax, lab="Lineage score difference"):
    ax.set_xlabel(lab)
    ax.tick_params(axis="x", length=3, pad=2)


def ci(ax, row, y, col):
    ax.plot([row.lower, row.upper], [y, y], color=col, lw=1.35)
    ax.scatter(row["mean"], y, s=20, color=col, edgecolors="k", lw=0.35, zorder=3)


query = "left=='MonoMac' and right=='DC' and program=='IL1R2 response'"
x = load("reversal").query("eligible")
a = axis("A", 0.108, 0.710, 0.344, 0.227)
a.axhline(0, c="k", lw=0.5)
a.axvline(0, c="k", lw=0.5)
a.plot([-1.5, 1.5], [-1.5, 1.5], c="k", ls=":", lw=0.65)
for sel, col, size in [
    (x[x.q_rev >= 0.05], "#8AB6D6", 5),
    (x[x.q_rev < 0.05], purple, 17),
    (x.query(query), tis, 34),
]:
    a.scatter(
        sel.blood_mean,
        sel.tissue_mean,
        s=size,
        color=col,
        edgecolor="k" if size > 10 else "none",
        linewidth=0.35,
    )
a.set_xscale("asinh", linear_width=0.02)
a.set_yscale("asinh", linear_width=0.02)
for xy in [a.xaxis, a.yaxis]:
    xy.set_ticks([-1, -0.1, 0, 0.1, 1], ["−1", "−0.1", "0", "0.1", "1"])
    xy.set_minor_locator(mpl.ticker.NullLocator())
a.set_xlim(-1.55, 1.55)
a.set_ylim(-1.55, 1.55)
setx(a, "Blood score difference")
a.set_ylabel("Tissue score difference")
a.annotate(
    "IL1R2 set", xy=(-0.03514, 0.1319), xytext=(-1.1, 0.46), arrowprops=dict(arrowstyle="-", lw=0.7)
)
a.text(0.02, 1.07, "19 of 1,187 contrasts reversed", transform=a.transAxes)
a = axis("B", 0.665, 0.710, 0.315, 0.227)
sel = load("source_scores").query(query + " and status=='Combined'").copy()
groups = ["Blood", "Gut", "Skin", "Lung", "Gingiva", "Other"]
sel.loc[~sel.site.isin(groups), "site"] = "Other"
rng = np.random.default_rng(2)
for j, site in enumerate(groups):
    t = sel[sel.site == site]
    a.scatter(
        t["diff"],
        j + rng.uniform(-0.22, 0.22, len(t)),
        s=17,
        edgecolor="k",
        lw=0.3,
        c=blood if not j else tis,
    )
a.set_yticks(range(len(groups)), [f"{k} ({sum(sel.site == k)})" for k in groups])
a.invert_yaxis()
clean(a)
setx(a, "Monocytes/macrophages − DC")
a.set_xticks([-0.05, 0.05, 0.15, 0.25])
a.set_xlim(-0.067, 0.255)
a.text(0.02, 1.07, "IL1R2 program   q = 0.0013", transform=a.transAxes)
a = axis("C", 0.142, 0.401, 0.305, 0.208)
sel = load("decomposition").query(query).copy().rename(columns={"estimate": "mean"})
for j, (_, t) in enumerate(sel.iterrows()):
    ci(a, t, j, ["black", purple, green, "#EA945A"][j])
a.set_yticks(range(4), ["Observed", "Subtype mix", "Within subtype", "Unresolved"])
a.set_ylim(3.5, -0.5)
a.set_xticks([0, 0.05, 0.1, 0.15, 0.2])
clean(a)
setx(a, "Change from blood to tissue")
a = axis("D", 0.715, 0.401, 0.264, 0.208)
sel = load("sensitivity").set_index("test")
cats = ["All", "Monocytes", "Conventional DC", "No C1Q", "No leading three", "No IL1R2"]
for j, k in enumerate(cats):
    for nm, offset, col in [("blood", -0.16, blood), ("tissue", 0.16, tis)]:
        t = sel.loc[k].filter(like=nm + "_")
        t.index = t.index.str.replace(nm + "_", "")
        ci(a, t, j + offset, col)
a.set_yticks(
    range(6), ["All cells", "Monocytes", "cDCs", "Omit C1QB/C", "Omit top three", "Omit IL1R2"]
)
a.set_ylim(5.55, -0.55)
clean(a)
setx(a, "Lineage difference")
a.set_xlim(-0.06, 0.17)
a.set_xticks([-0.05, 0, 0.05, 0.1, 0.15])
a = axis("E", 0.112, 0.082, 0.34, 0.216)
sel = (
    load("drivers")
    .set_index("gene")
    .loc[["C1QB", "C1QC", "DDIT4", "VSIG4", "FLT3", "THBS1", "AREG", "IL1R2"]]
)
for j, (gene, t) in enumerate(sel.iterrows()):
    a.plot([t.Blood, t.Tissue], [j, j], lw=0.95, color="k")
    a.scatter(
        [t.Blood, t.Tissue], [j, j], s=21, color=[blood, tis], edgecolor="k", lw=0.3, zorder=3
    )
a.set_yticks(range(len(sel)), sel.index)
a.invert_yaxis()
clean(a)
a.set_xticks([-0.02, 0, 0.02, 0.04])
setx(a, "Gene term in lineage difference")
a = axis("F", 0.682, 0.082, 0.295, 0.216)
sel = load("replication").query(query).iloc[0]
for j, k in enumerate(["blood", "tissue", "change"]):
    t = pd.Series(
        [sel[k + "_" + l] for l in ["diff", "lo", "hi"]], index=["mean", "lower", "upper"]
    )
    ci(a, t, j, [blood, tis, purple][j])
a.set_yticks([0, 1, 2], ["Blood", "Ileum", "Change"])
a.set_ylim(2.75, -0.62)
a.set_xticks([0, 0.05, 0.1, 0.15])
clean(a)
setx(a, "Monocytes/macrophages − DC")
a.text(0.01, 1.06, "35 matched donors", transform=a.transAxes)
a.text(0.081, 2.59, "Reversal q = 0.043", ha="center")
from matplotlib.lines import Line2D

fig.legend(
    handles=[
        Line2D([], [], color=k, ls="", marker="o", label=l, markersize=5)
        for k, l in [(blood, "Blood"), (tis, "Tissue")]
    ],
    ncols=2,
    bbox_to_anchor=(0.792, 0.641),
    loc="center",
    frameon=False,
    handletextpad=0.2,
    columnspacing=0.85,
)
out = D / "Lineage_reversals.pdf"
fig.savefig(out)
doc = fitz.open(out)
page = doc[0]
fonts = {
    s["font"]
    for b in page.get_text("dict")["blocks"]
    for l in b.get("lines", [])
    for s in l["spans"]
}
assert len(fonts) == 2 and all("Arial" in n for n in fonts)
assert (
    min(
        s["size"]
        for b in page.get_text("dict")["blocks"]
        for l in b.get("lines", [])
        for s in l["spans"]
    )
    >= 8.99
)
assert not page.get_images() and all(doc.extract_font(f[0])[3] for f in page.get_fonts())
print(fonts)
page.get_pixmap(matrix=fitz.Matrix(1.55, 1.55)).save(D / "Preview.png")
