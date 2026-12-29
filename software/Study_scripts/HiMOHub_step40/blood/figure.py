import os

"""Vector figure, publication dimensions in points. Legend and methods in Methods.md."""
from prepare import *
from analysis import zr
from matplotlib import font_manager as fm
from matplotlib.lines import Line2D
import matplotlib as mpl
from pathlib import Path
import matplotlib.pyplot as plt
import fitz

for name in ["ARIAL", "ARIALBD"]:
    f = Path(os.environ["ARIAL_DIR"]) / (name + ".TTF")
    assert f.is_file()
    fm.fontManager.addfont(str(f))
for weight in ["normal", "bold"]:
    assert (
        "arial"
        in fm.findfont(
            fm.FontProperties(family="Arial", weight=weight), fallback_to_default=False
        ).lower()
    )
mpl.rcParams.update(
    {
        "font.family": "Arial",
        "font.size": 9,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.linewidth": 0.72,
        "axes.labelsize": 10,
        "xtick.labelsize": 9,
        "ytick.labelsize": 9,
        "xtick.major.width": 0.65,
        "ytick.major.width": 0.65,
        "ytick.major.size": 3,
        "xtick.major.size": 3,
        "text.color": "black",
        "axes.labelcolor": "black",
        "axes.unicode_minus": True,
        "legend.fontsize": 9,
    }
)
w, h = 518, 632
fig = plt.figure(figsize=(w / 72, h / 72))


def axis(x, y, dx, dy):
    return fig.add_axes([x / w, (h - y - dy) / h, dx / w, dy / h])


def txt(x, y, t, fs=9, weight="normal", ha="left"):
    return fig.text(x / w, 1 - y / h, t, ha=ha, va="top", weight=weight, fontsize=fs)


def tag(x, y, label):
    txt(x, y, label, 14, "bold")


def key(x, y, name, c, m="o"):
    fig.add_artist(
        Line2D(
            [x / w],
            [(h - y - 5) / h],
            marker=m,
            ms=5,
            mec=c,
            mfc=c,
            transform=fig.transFigure,
            lw=0,
        )
    )
    txt(x + 7, y, name)


def forest(ax, labels, groups, xlim, ticks, xlab):
    ax.set_xlim(*xlim)
    ax.set_ylim(len(labels) - 0.5, -0.5)
    ax.set_yticks(np.arange(len(labels)), labels)
    ax.set_xticks(ticks)
    ax.set_xlabel(xlab, labelpad=2)
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", length=0, pad=4)
    ax.axvline(0, lw=0.75, c="black", ls=(0, (2, 2)), zorder=1)
    for i in range(0, len(labels), 2):
        ax.axhspan(i - 0.5, i + 0.5, color="#f0f4f8", lw=0, zorder=0)
    for j, (table, c, m) in enumerate(groups):
        assert len(table) == len(labels) and table.lo.min() >= xlim[0] and table.hi.max() <= xlim[1]
        for i, r in enumerate(table.itertuples()):
            y = i + (j - 0.5) * 0.36
            ax.plot([r.lo, r.hi], [y, y], lw=1.15, color=c, zorder=2)
            ax.plot(
                r.beta,
                y,
                marker=m,
                mfc=c if r.q < 0.05 else "white",
                mec=c,
                mew=1.05,
                ms=4.3,
                lw=0,
                zorder=3,
            )


s = pd.read_table(out / "estimates.tsv")
q = pd.read_table(out / "conjunction.tsv").set_index("program")
teal = "#418875"
blue = "#276D9F"
red = "#E05F48"
violet = "#726BAE"
order = [
    "S100 response",
    "Immunoglobulin",
    "Early response",
    "OSM / HBEGF",
    "IFN response",
    "Matrix turnover",
    "Cell stress",
    "HLA-DQA2 / FIBCD1",
    "Collagen",
    "Complement / ECM",
    "pDC identity",
    "IL1R2 response",
    "SLC4A10 / IL23R",
    "EEF1G / NME2",
    "Gut secretion",
]
assert set(order) == set(markers.index[markers.coordination == "Replicated"])
tag(3, 3, "A")
tag(302, 3, "B")
key(102, 6, "IBDome (50)", violet)
key(186, 6, "MSCCR (451)", teal, "s")
key(329, 6, "Gut RNA", red)
key(401, 6, "Blood RNA", blue, "s")
a = axis(102, 25, 181, 231)
b = axis(325, 25, 185, 231)
A = s[s.family == "regional"]
B = s[s.family == "burden"]
forest(
    a,
    order,
    [
        (A[A.study == site].set_index("program").loc[order], c, m)
        for site, c, m in [("IBDome", violet, "o"), ("MSCCR", teal, "s")]
    ],
    (-1, 4.3),
    [-1, 0, 1, 2, 3, 4],
    "Within-person injury slope",
)
forest(
    b,
    [""] * 15,
    [
        (B[B.outcome == v].set_index("program").loc[order], c, m)
        for v, c, m in [("Gut", red, "o"), ("Blood", blue, "s")]
    ],
    (-0.35, 0.62),
    [-0.3, 0, 0.3, 0.6],
    "Activity slope in MSCCR",
)
G, Bld, D, C = pd.read_pickle(tmp / "scores.pkl")["MSCCR"]
M = np.c_[np.ones(len(C)), C]


def res(x):
    x = zr(x).to_numpy()
    return x - M @ np.linalg.lstsq(M, x, rcond=None)[0]


x = res(D)
for i, k in enumerate(["IFN response", "S100 response"]):
    j = i * 261
    tag(3 + j, 297, "CD"[i])
    txt(j + 27, 299, k, 10, "bold")
    r = B[(B.program == k) & B.outcome.eq("Gut minus blood")].iloc[0]
    txt(j + 246, 299, "q < 0.0001" if r.q < 0.0001 else f"q = {r.q:.3f}", ha="right")
    ax = axis(j + 39, 319, 208, 121)
    y = res(G[k]) - res(Bld[k])
    assert np.isclose(x @ y / (x @ x), r.beta)
    ax.axhline(0, color="black", lw=0.6, ls="--")
    ax.scatter(x, y, s=7, alpha=0.24, color=blue, lw=0)
    ran = np.linspace(x.min(), x.max(), 101)
    ax.plot(ran, ran * r.beta, c=red, lw=1.8)
    ax.fill_between(ran, ran * r.lo, ran * r.hi, color=red, alpha=0.22, lw=0)
    ax.set_xlabel("Mean Nancy index (adjusted rank)", labelpad=2)
    ax.set_ylabel("Gut minus blood", labelpad=2)
    ax.set_yticks([-3, 0, 3])
    ax.set_ylim(-4.5, 4.5)
    ax.set_xticks([-1, 0, 1, 2])
    assert np.max(abs(y)) < 4.5
tag(3, 481, "E")
tag(278, 481, "F")
key(90, 484, "MSCCR", teal)
key(164, 484, "GSE100833", violet, "s")
key(365, 484, "Base", blue)
key(411, 484, "With injury", red, "s")
l = ["Epithelial stress", "IFN response", "IL4I1 / IDO1", "Matrix turnover", "PLVAP vessels"]
assert set(l) == set(q.index[q.supported])
e = axis(81, 506, 177, 93)
forest(
    e,
    l,
    [
        (
            s[(s.study == n) & s.family.eq(f) & s.outcome.eq("Gut minus blood")]
            .set_index("program")
            .loc[l],
            c,
            m,
        )
        for n, f, c, m in [
            ("MSCCR", "burden", teal, "o"),
            ("GSE100833 baseline", "external_burden", violet, "s"),
        ]
    ],
    (-0.03, 1.02),
    [0, 0.25, 0.5, 0.75, 1],
    "Gut minus blood slope",
)
f = axis(373, 506, 135, 93)
ser = s[s.family.eq("serum_omitting_target")]
lk = [
    ("Early response", "IL6"),
    ("Early response", "CCL20"),
    ("Early response", "CXCL1"),
    ("IFN response", "CXCL9"),
    ("OSM / HBEGF", "OSM"),
]
forest(
    f,
    ["Early  /  IL-6", "Early  /  CCL20", "Early  /  CXCL1", "IFN  /  CXCL9", "OSM  /  OSM"],
    [
        (ser[ser.outcome.eq(model)].set_index(["program", "protein"]).loc[lk], c, m)
        for model, c, m in [("Base", blue, "o"), ("Activity", red, "s")]
    ],
    (-0.12, 0.56),
    [0, 0.2, 0.4],
    "Serum protein slope",
)
path = out / "Blood40.pdf"
fig.savefig(path)
doc = fitz.open(path)
fonts = {u[3] for u in doc[0].get_fonts()}
assert len(fonts) == 2 and all("Arial" in f for f in fonts) and any("Bold" in f for f in fonts)
print("Fonts", fonts)
for item in doc[0].get_text("dict")["blocks"]:
    for line in item.get("lines", []):
        for span in line["spans"]:
            assert span["size"] >= 8.95 and span["color"] == 0
            x0, y0, x1, y1 = span["bbox"]
            assert x0 >= 0 and y0 >= 0 and x1 <= w and y1 <= h, (span["text"], span["bbox"])
doc[0].get_pixmap(matrix=fitz.Matrix(1.6, 1.6)).save(tmp / "check.png")
