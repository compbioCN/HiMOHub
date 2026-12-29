"""S66, publication scale with independently cropped vector panels."""

from himofig import *
from extract import panels
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.ticker import MaxNLocator
from matplotlib.patches import Patch
import qa_pdf

D = HERE / "origin25"
Q = D / "private"
O = D / "public"


def table(k):
    return pd.read_table(O / ("Origin25_" + k + ".tsv"))


p = Page("S66", 245)
keys = [
    "IBD IN",
    "IBD II",
    "IBD NN",
    "PsO day 3",
    "PsO day 14",
    "PsO week 28",
    "SSc TOFA",
    "SSc placebo",
    "RA fluid",
    "RA synovium",
    "COPD",
    "ANCA-GN",
]
names = [
    "IBD I–N",
    "IBD I–I",
    "IBD N–N",
    "PsO d3",
    "PsO d14",
    "PsO w28",
    "SSc TOFA",
    "SSc placebo",
    "RA fluid",
    "RA synovium",
    "COPD lung",
    "ANCA kidney",
]
a = p.panel("A", (0, 0, 86, 87), "Six-gene sources before and after therapy", (25, 16, 4, 14))
t = table("profiles").query("program=='Inflammatory pool' and term=='Share'")
cols = ["Fibroblast", "Epithelial", "Endothelial", "MonoMac", "T", "DC"]
colors = [LINE[c] for c in cols] + ["#e2d6b9"]
lab = ["Fib", "Epi", "Endo", "MP", "T", "DC", "Other"]
for j, k in enumerate(keys[:9]):
    for i in [0, 1]:
        z = t[(t.contrast == k) & (t.visit == i)].set_index("source")["mean"]
        x = z.reindex(cols, fill_value=0).tolist() + [z.drop(cols, errors="ignore").sum()]
        assert np.isclose(sum(x), 100)
        prev = 0
        for v, c in zip(x, colors):
            a.barh(j + (i - 0.5) * 0.39, v, left=prev, color=c, height=0.35, ec="none")
            prev += v
a.legend(
    handles=[Patch(fc=c, label=l) for c, l in zip(colors, lab)],
    ncol=7,
    loc="lower right",
    bbox_to_anchor=(1.04, 1.02),
    frameon=False,
    columnspacing=0.62,
    handlelength=0.88,
    handletextpad=0.3,
    borderaxespad=0,
)
a.set_yticks(range(9), names[:9])
a.set_xticks([0, 25, 50, 75, 100])
a.set_ylim(8.5, -0.5)
a.spines["left"].set_visible(False)
a.tick_params(axis="y", length=0)
a.set_xlim(0, 100)
a.set_xlabel("Source share (%)")
a = p.panel("B", (86, 0, 97, 87), "RNA changes across tissues", (24, 22, 3, 15))
s = table("changes").query("level=='All' and term=='Contribution'")
s["value"] = s.beta / (s.start + s.end)


def mat(k):
    return s.pivot(index="contrast", columns="program", values=k).loc[keys, list(panels)].values


color = LinearSegmentedColormap.from_list("change", [BLUE, "#a5cae6", "white", "#f4b5a4", RED])
color.set_bad("#e9e7e2")
im = a.imshow(mat("value"), cmap=color, vmin=-1, vmax=1, aspect="auto", interpolation="nearest")
a.set_yticks(range(12), names)
a.set_xticks(
    np.arange(11),
    [
        "Pool",
        "IFN",
        "CXCL9/10",
        "Cytotoxic",
        "C1q",
        "IgG",
        "Retention",
        "Adhesion",
        "Junction",
        "Collagen",
        "Alarmin",
    ],
    rotation=60,
    ha="left",
    va="bottom",
    rotation_mode="anchor",
)
a.xaxis.tick_top()
a.spines[:].set_visible(False)
a.tick_params(length=0)
i, j = np.where(mat("q") < 0.05)
a.scatter(j, i, c="black", s=8)
i, j = np.where(~np.isfinite(mat("value")))
a.scatter(j, i, c="black", s=10, marker="x", lw=0.8)
a.axhline(8.5, color="black", lw=1.1)
b = p.sub((142, 76, 34, 2.5))
p.fig.colorbar(im, cax=b, ticks=[-1, 0, 1], orientation="horizontal")
p.fig.text(88 / p.w, 1 - 78 / p.h, "Change / sum", ha="left", va="center")
v = table("partition").query("program=='Inflammatory pool'")
for i, (k, l, title) in enumerate(
    [
        ("IBD IN", "Fibroblast", "IBD fibroblasts"),
        ("PsO week 28", "Epithelial", "PsO epithelium"),
        ("SSc TOFA", "Endothelial", "SSc endothelium"),
        ("RA fluid", "MonoMac", "RA fluid MPs"),
    ]
):
    box = [(0, 87, 57, 47), (57, 87, 42, 47), (99, 87, 42, 47), (141, 87, 42, 47)][i]
    a = p.panel("CDEF"[i], box, title, (22 if not i else 6, 12, 5, 14))
    a.axvline(0, c="black", ls=":", lw=0.7)
    z = (
        v[(v.contrast == k) & (v.source == l)]
        .set_index("component")
        .loc[["Abundance", "Expression", "Total"]]
    )
    for j, r in enumerate(z.itertuples()):
        c = LINE[l] if j != 2 else "black"
        a.plot([r.lo, r.hi], [j] * 2, c=c, lw=1.4)
        a.plot(r.beta, j, "o", ms=5, mfc=c if r.q < 0.05 else "white", mec=c)
    a.text(
        0.50,
        1.04,
        "Fraction q = %.3f" % z.q.iloc[0],
        ha="center",
        va="bottom",
        transform=a.transAxes,
    )
    a.set_yticks(range(3), ["Fraction", "Per cell", "Total"] if i == 0 else [""] * 3)
    a.set_ylim(2.5, -0.5)
    a.spines["left"].set_visible(False)
    a.tick_params(axis="y", length=0)
    a.xaxis.set_major_locator(MaxNLocator(3))
    a.set_xlabel("Change (CP10k)")
x = pd.read_pickle(Q / "joint.pkl")
for i, (k, ttl) in enumerate(
    [("IBD IN", "Gut, I–N"), ("IBD II", "Gut, I–I"), ("PsO week 28", "Skin, week 28")]
):
    a = p.panel("GHI"[i], (61 * i, 134, 61, 58), ttl, (16, 12, 5, 14))
    z = (x[k].loc[1] - x[k].loc[0]).groupby("donor").mean()
    y = z["Matrix synthesis"]
    m = z.C1q
    a.axvline(0, c="black", lw=0.65, zorder=-2)
    a.axhline(0, c="black", lw=0.65, zorder=-2)
    a.scatter(
        m,
        y,
        c=np.where((y > 0) & (m < 0), TEAL, np.where((y < 0) & (m > 0), RED, PURPLE)),
        s=25,
        ec="black",
        lw=0.35,
    )
    a.set_xlabel("Δ C1q (CP10k)")
    a.set_ylabel("Δ collagen (CP10k)")
    a.xaxis.set_major_locator(MaxNLocator(4))
    a.yaxis.set_major_locator(MaxNLocator(4))
    a.margins(0.1)
    a.text(
        0.02,
        0.98,
        f"{sum((y > 0) & (m < 0))}/{len(y)}",
        transform=a.transAxes,
        va="top",
        weight="bold",
    )
t = table("joint").query("q<0.05").copy()
s = table("contrast")
short = dict(
    zip(
        panels,
        [
            "Pool",
            "IFN",
            "CXCL9/10",
            "Cytotoxic",
            "C1q",
            "IgG",
            "T retention",
            "Adhesion",
            "Junction",
            "Collagen",
            "Alarmin",
        ],
    )
)
g = t.merge(s, on=["A", "B"], validate="1:1", suffixes=("_joint", "_history")).sort_values(
    ["A", "B"]
)
for i, (tag, title) in enumerate(
    [("gut", "IBD I–N"), ("skin", "PsO week 28"), ("history", "I–N versus I–I")]
):
    box = [(0, 192, 83, 53), (83, 192, 50, 53), (133, 192, 50, 53)][i]
    a = p.panel("JKL"[i], box, title, (37 if i == 0 else 5, 8, 5, 14))
    a.axvline(0, c="black", lw=0.6, ls=":")
    for j, (_, r) in enumerate(g.iterrows()):
        lab = "" if i == 2 else "_" + tag
        q = r.q_history if i == 2 else r.q_joint
        c = [BLUE, TEAL, PURPLE][i]
        a.plot([r["lo" + lab], r["hi" + lab]], [j, j], lw=1.1, c=c)
        a.plot(r["beta" + lab], j, "o", mfc=c if q < 0.05 else "white", mec=c, ms=4)
    a.set_ylim(len(g) - 0.5, -0.5)
    a.set_yticks(
        range(len(g)),
        [f"{short[y.B]} vs {short[y.A]}" for y in g.itertuples()] if i == 0 else [""] * len(g),
    )
    a.spines["left"].set_visible(False)
    a.tick_params(axis="y", length=0)
    a.set_xlabel("Share shift (pp)")
    a.xaxis.set_major_locator(MaxNLocator(4))
p.save()
print(qa_pdf.audit("S66", HERE / "output")[0][:20])
