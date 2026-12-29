from himofig import *
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
import qa_pdf

D = Path(__file__).resolve().parent
V = D.parents[1] / "HiMOHub_step21"
sys.path.insert(0, str(V / "neighborhood"))
from features import P


def rd(k):
    return pd.read_table(D / "public" / (k + ".tsv"))


def star(v):
    return "***" if v < 0.001 else "**" if v < 0.01 else "*" if v < 0.05 else ""


p = Page("S54", 246)
org = ["Colon", "Kidney"]
dual = [BLUE, PURPLE]


def lg(a, colors, txt, pos):
    hs = [
        Line2D([], [], marker="o", lw=0, mec=c, mfc=c, ms=4.5, label=v) for c, v in zip(colors, txt)
    ]
    a.legend(
        handles=hs,
        ncol=len(hs),
        loc="lower center",
        bbox_to_anchor=pos,
        borderaxespad=0,
        handlelength=0.5,
        columnspacing=0.7,
    )


def forest(a, h, labels, xlab, colors, xlim, ticks):
    a.axvline(0, color="black", ls=":", lw=0.6)
    assert len(h) == len(labels)
    for i, r in enumerate(h.itertuples()):
        c = colors[i % len(colors)]
        a.plot([r.lo, r.hi], [i, i], c=c, lw=1.25)
        a.plot(r.beta, i, "o", ms=4.3, mec=c, mfc=c if r.q < 0.05 else "white")
        if r.q < 0.05:
            a.annotate(
                star(r.q), (r.hi, i), xytext=(1.4, -1.4), textcoords="offset points", va="center"
            )
    a.set(
        ylim=(len(labels) - 0.48, -0.5),
        yticks=range(len(labels)),
        yticklabels=labels,
        xlabel=xlab,
        xlim=xlim,
        xticks=ticks,
    )
    a.tick_params(axis="y", length=0)
    a.spines["left"].set_visible(False)


best = 0
for f in sorted((V / "niches/private").glob("sp_*.npz")):
    d = np.load(f)
    if str(d["organ"]) != "Colon" or str(d["dx"]) == "HC":
        continue
    tab = pd.crosstab(d["field"], d["c"])
    ix = tab[[0, 1]].min(axis=1)
    if ix.max() > best:
        best = ix.max()
        y = dict(d)
        fid = ix.idxmax()
        code = f.stem
ix = y["field"] == fid
x = y["xy"][ix]
c = y["c"][ix]
z = y["adj"][ix]
print("selection", code, str(y["dx"]), fid, len(x), np.bincount(c + 1), flush=True)
my = LINE["MonoMac"]
tc = LINE["T"]
for j, title in enumerate(["Colonic cell types", "T cell and myeloid RNA", "Interferon response"]):
    a = p.panel("ABC"[j], (j * 61, 0, 61, 55), title, (1, 14, 1, 1))
    a.scatter(*x.T, s=2.5, color="#dde4ed", lw=0)
    if j == 0:
        cs = [my, tc, LINE["Epithelial"], LINE["Fibroblast"]]
        for l, u in enumerate(cs):
            a.scatter(*x[c == l].T, s=3.5, color=u, lw=0)
        lg(a, cs, ["M", "T", "Epi", "Fib"], (0.5, 1.005))
    else:
        for l, (g, co) in enumerate(
            zip([["S100", "Cytotoxic"], ["IFN", "IFN"]][j - 1], [BLUE, PURPLE])
        ):
            k = list(P).index(g)
            high = (c == l) & (z[:, k] >= np.nanquantile(y["adj"][y["c"] == l, k], 0.80))
            a.scatter(*x[high].T, s=8, color=co, edgecolor="white", lw=0.14)
        lg(a, dual, ["M, S100", "T, cytotoxic"] if j == 1 else ["M, IFN", "T, IFN"], (0.5, 1.005))
    a.set(xlim=(-40, 5500), ylim=(3680, -30), aspect="equal")
    a.axis("off")
v = rd("Location_programs")
abbr = {
    "Myeloid": "M",
    "T cells": "T",
    "Epithelial": "Epi",
    "Fibroblast": "Fib",
    "Cytotoxic": "Cyto",
    "Homing": "Home",
    "Remodel": "MMP",
    "IFN": "IFN",
    "CXCL": "CXCL",
    "Early": "Early",
}
for j, (key, title) in enumerate(
    zip(["Cytotoxic", "S100", "IFN"], ["T cell cytotoxicity", "Myeloid S100", "Myeloid IFN"])
):
    a = p.panel("DEF"[j], (61 * j, 55, 61, 67), title, (20, 14, 4, 12))
    a.axvline(0, color="black", lw=0.65, ls=":")
    for r, organ in enumerate(org):
        h = v[(v.organ == organ) & (v.neighbor == key)].reset_index(drop=True)
        assert len(h) == 8
        names = [abbr[m] + " " + abbr[n] for m, n in zip(h.lineage, h.center)]
        for i, u in enumerate(h.itertuples()):
            yy = i + (r - 0.5) * 0.35
            a.plot([u.lo, u.hi], [yy] * 2, c=dual[r], lw=1.2)
            a.plot(u.effect, yy, "o", ms=3.7, mfc=dual[r] if u.q < 0.05 else "white", mec=dual[r])
            if u.q < 0.05:
                a.annotate(
                    star(u.q),
                    (u.hi, yy),
                    xytext=(1.5, -1.5),
                    textcoords="offset points",
                    va="center",
                )
    a.set(
        yticks=range(8),
        yticklabels=names,
        xticks=[-0.05, 0, 0.05, 0.1],
        xticklabels=["−.05", "0", ".05", ".10"],
        ylim=(7.5, -0.5),
        xlim=(-0.069, 0.142),
        xlabel="Partial r",
    )
    a.tick_params(axis="y", length=0)
    a.spines["left"].set_visible(False)
    lg(a, dual, org, (0.42, 1.005))
tt = rd("Bowel_Tprofiles").query('version=="Original"')
order = tt.study.unique().tolist()
cmap = LinearSegmentedColormap.from_list("shift", [BLUE, "#c4e0ec", "white", "#fad7be", RED])
colors = {"Skin": PAL[3], "Gut": TEAL, "Joint": PURPLE, "All": BLUE}


def heat(a, h, keys, lab, lim, bar, order0):
    s = h.pivot(index="study", columns="measure", values="beta").loc[order0, keys]
    q = h.pivot(index="study", columns="measure", values="q").loc[order0, keys]
    im = a.imshow(s, cmap=cmap, vmin=-lim, vmax=lim, aspect="auto", interpolation="nearest")
    a.set(xticks=range(len(lab)), xticklabels=lab, yticks=range(len(s)), yticklabels=s.index)
    a.xaxis.tick_top()
    a.tick_params(length=0)
    a.spines[:].set_visible(False)
    yr, xr = np.where(q.to_numpy() < 0.05)
    a.scatter(xr, yr, s=9, c="k", lw=0)
    cb = p.fig.colorbar(im, cax=p.sub(bar), orientation="horizontal", ticks=[-lim, 0, lim])
    cb.outline.set_linewidth(0.4)
    cb.ax.tick_params(length=1.3, pad=1)


a = p.panel("G", (0, 122, 63, 66), "Tissue RNA change", (21, 13, 3, 10))
heat(
    a,
    tt,
    ["Residency", "T17", "T markers"],
    ["Resid.", "T17", "T cell"],
    1.6,
    (24, 179, 33, 2.6),
    order,
)
a = p.panel("H", (63, 122, 62, 66), "Residency minus T17", (21, 11, 3, 12))
u = tt[tt.measure == "Contrast"]
forest(a, u, u.study, "Change (SD)", u.tissue.map(colors).to_list(), (-1.45, 2.35), [-1, 0, 1, 2])
for j in [5.5, 9.5]:
    a.axhline(j, lw=0.5, color="#b1bdca")
s = rd("Bowel_Tsummary").query("version=='Original' and tissue!='Skin and gut'")
a = p.panel("I", (125, 122, 58, 66), "Study means", (16, 12, 4, 12))
v = s.query("endpoint=='Changes' and measure=='Contrast'")
h = pd.concat([s.query("endpoint=='Changes' and tissue=='All' and measure!='Contrast'"), v])
forest(
    a,
    h,
    ["Resid.", "T cell", "T17", "Skin", "Gut", "Joint", "All"],
    "Change (SD)",
    [BLUE] * 3 + v.tissue.map(colors).tolist(),
    (-1.22, 1.16),
    [-1, 0, 1],
)
a.axhline(2.5, lw=0.5, color="#b1bdca")
a = p.panel("J", (0, 188, 63, 58), "Active vs placebo", (21, 10, 3, 12))
v = rd("Bowel_Tcontrol").query("version=='Original'")
h = pd.concat([v, s.query("endpoint=='Placebo' and tissue=='All'")])
forest(
    a,
    h,
    list(v.study) + ["All"],
    "Contrast (SD)",
    h.tissue.map(colors).to_list(),
    (-1.55, 2.1),
    [-1, 0, 1, 2],
)
a = p.panel("K", (63, 188, 62, 58), "RNA associations", (21, 13, 3, 10))
v = rd("Bowel_Tcoupling").query("version=='Original'")
heat(
    a,
    v,
    ["IFN", "Chemokine", "Barrier"],
    ["IFN", "CXCL", "Epi."],
    1.2,
    (86, 237, 34, 2.5),
    v.study.unique(),
)
a = p.panel("L", (125, 188, 58, 58), "Association by tissue", (17, 9, 4, 12))
v = s.query("endpoint=='Joint RNA'")
h = pd.concat([v[v.measure == k] for k in ["IFN", "Chemokine", "Barrier"]])
ylabels = [
    {"IFN": "IFN", "Chemokine": "CX", "Barrier": "Epi"}[k]
    + " "
    + {"All": "all", "Joint": "J", "Skin": "S"}[r]
    for k, r in zip(h.measure, h.tissue)
]
forest(a, h, ylabels, "Slope", h.tissue.map(colors).tolist(), (-1.5, 1.75), [-1, 0, 1])
for j in [2.5, 5.5]:
    a.axhline(j, lw=0.45, color="#b1bdca")
p.save()
print(qa_pdf.audit("S54", HERE / "output")[0][:10])
