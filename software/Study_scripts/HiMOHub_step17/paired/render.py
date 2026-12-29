"""S34 print layout in millimeters."""

import pickle
from himofig import *
import qa_pdf
from matplotlib.patches import Rectangle, Patch
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from scipy import stats as st

D = Path(__file__).resolve().parent
local, serial, pred = pickle.load(open(D / "local/scores.pkl", "rb"))


def tab(n):
    return pd.read_table(D / "public" / f"{n}.tsv")


effects = tab("effects")
lineages = tab("lineages")
hold = tab("holdout")
contrasts = tab("contrasts")
keys = list(local)
short = ["Skin", "Stable", "Acute", "Ileum", "CD", "UC"]
fig = Page("S34", 247)
rng = np.random.default_rng(375)


def star(q):
    return "***" if q < 0.001 else "**" if q < 0.01 else "*" if q < 0.05 else ""


def rank(j, letter, p, tissue, liquid, head):
    d = local[keys[j]]
    sel = d.high & d.low
    a = fig.panel(letter, p, head + f" ({sel.sum()}/{len(d)})", pad=(13, 7.6, 3.5, 11))
    a.add_patch(Rectangle((0, 200 / 3), 50, 100 / 3, color="#FBE5DE", lw=0))
    a.axvline(50, lw=0.65, color="k", ls=":")
    a.axhline(200 / 3, lw=0.65, color="k", ls=":")
    x = (d.b.rank() - 0.5) * 100 / len(d)
    y = (d.l.rank() - 0.5) * 100 / len(d)
    for r, c in [(~sel, BLUE), (sel, RED)]:
        a.scatter(
            x[r],
            y[r],
            s=14 if c == RED else 11,
            lw=0.28,
            ec="white",
            fc=c,
            alpha=1 if c == RED else 0.85,
        )
    a.set(
        xlim=(-2, 102),
        ylim=(-2, 102),
        xticks=[0, 50, 100],
        yticks=[0, 67, 100],
        xlabel=liquid + " rank (%)",
        ylabel=tissue + " rank (%)",
    )


def path(j, letter, x):
    d = local[keys[j]]
    a = fig.panel(letter, (x, 44, 45.75, 44), short[j] + ", low serum", (11, 7, 2, 11.5))
    info = contrasts[(contrasts.study == keys[j]) & (contrasts.outcome == "pathology")].iloc[0]
    top = 17 if j == 4 else 24
    for w, clr in enumerate([BLUE, RED]):
        v = d[d.low & (d.high == bool(w))].pathology
        for val, sub in v.groupby(v):
            z = rng.permutation(sub.index)
            if len(z) <= 6:
                xs = (np.arange(len(z)) - (len(z) - 1) / 2) * 0.113
                ys = np.full(len(z), val)
            else:
                xs = np.linspace(-0.40, 0.40, len(z))
                ys = np.full(len(z), val)
            for sel, mark in [
                (d.loc[z, "resected"].to_numpy() == 1, "^"),
                (d.loc[z, "resected"].to_numpy() == 0, "o"),
            ]:
                a.scatter(
                    w + xs[sel],
                    ys[sel],
                    s=11 if mark == "^" else (8.5 if len(z) < 8 else 5),
                    fc="white" if mark == "^" else clr,
                    ec=clr if mark == "^" else "white",
                    lw=0.73 if mark == "^" else 0.2,
                    marker=mark,
                )
        a.plot([w - 0.255, w + 0.255], [v.mean()] * 2, color="black", lw=1.4)
    a.set(
        xlim=(-0.5, 1.5),
        ylim=(-1.5, top),
        xticks=[0, 1],
        xticklabels=["Lower (" + str(info.n_other) + ")", "High (" + str(info.n_high) + ")"],
        yticks=[0, 5, 10, 15] if j == 4 else [0, 6, 12, 18],
        ylabel="Histology",
        xlabel="Mucosal RNA",
    )
    a.text(0.5, 0.985, "P = %.4f" % info.p, ha="center", va="top", transform=a.transAxes)


rank(0, "A", (0, 0, 45.75, 44), "Skin", "Blood", "Psoriasis")
rank(1, "B", (45.75, 0, 45.75, 44), "Sputum", "Blood", "Stable COPD")
rank(2, "C", (91.5, 0, 45.75, 44), "Sputum", "Blood", "Acute COPD")
rank(3, "D", (137.25, 0, 45.75, 44), "Ileum", "Blood", "CD ileum")
rank(4, "E", (0, 44, 45.75, 44), "Mucosa", "Serum", "CD")
path(4, "F", 45.75)
rank(5, "G", (91.5, 44, 45.75, 44), "Mucosa", "Serum", "UC")
path(5, "H", 137.25)


def forest(a, t, lab, xlim, xticks, xlabel, coef="beta", clr=PURPLE):
    a.axvline(0, ls=":", lw=0.8, color="black")
    for j, r in enumerate(t.itertuples()):
        col = clr[j] if type(clr) == list else clr
        a.plot([r.lo, r.hi], [j, j], color=col, lw=1.3)
        a.scatter([getattr(r, coef)], [j], s=22, fc=col, ec="white", lw=0.4, zorder=3)
        if hasattr(r, "q") and r.q < 0.05:
            a.text(
                r.hi + 0.033 * (xlim[1] - xlim[0]),
                j + 0.19,
                star(r.q),
                ha="left",
                va="center",
                size=9,
            )
    a.set(
        yticks=np.arange(len(lab)),
        yticklabels=lab,
        ylim=(len(lab) - 0.44, -0.56),
        xlim=xlim,
        xticks=xticks,
        xlabel=xlabel,
    )
    a.tick_params(axis="y", length=0, pad=3)
    a.spines["left"].set_visible(False)


def geteff(names):
    return effects[effects.family.isin(names)].set_index("study").loc[keys].reset_index()


a = fig.panel("I", (0, 88, 59, 53), "Local effector RNA", (14, 8, 3.5, 11))
forest(
    a,
    geteff(["effector_adjusted", "biopsy_adjusted"]),
    short,
    (-0.52, 1),
    [-0.5, 0, 0.5, 1],
    "Adjusted β",
)
a = fig.panel("J", (59, 88, 59, 53), "Effector associations", (14, 8, 1.5, 12))
cmap = LinearSegmentedColormap.from_list("cyto", ["#A5CBDE", "#FAFAFC", "#F1A486"])
vals = (
    effects[effects.family == "branches_eff"]
    .pivot(index="study", columns="predictor", values="beta")
    .loc[keys]
    .values
)
qs = (
    effects[effects.family == "branches_eff"]
    .pivot(index="study", columns="predictor", values="q")
    .loc[keys]
    .values
)
for r in range(6):
    for c in range(2):
        a.add_patch(
            Rectangle(
                (c - 0.5, r - 0.5),
                1,
                1,
                facecolor=cmap((vals[r, c] + 0.375) / 0.75),
                ec="white",
                lw=1,
            )
        )
        a.text(
            c, r, (f"{vals[r, c]:.2f}" + star(qs[r, c])).replace("-", "−"), ha="center", va="center"
        )
a.set(
    xticks=[0, 1],
    xticklabels=["CXCL9\nCXCL10", "CXCL8\nS100A12"],
    xlim=(-0.5, 1.5),
    yticks=range(6),
    yticklabels=short,
    ylim=(5.5, -0.5),
)
a.tick_params(length=0)
a.spines[:].set_visible(False)
a = fig.panel("K", (118, 88, 65, 53), "Change in effector RNA", (21, 8, 3, 11))
times = ["1", "12", "D001", "D007", "D015", "V3 DAY 12", "V4 DAY 28", "V6 DAY 84"]
t = effects[effects.family == "changes"].set_index("time").loc[times].reset_index()
forest(
    a,
    t,
    [
        "Skin W1",
        "Skin W12",
        "Stable D1",
        "Stable D7",
        "Stable D15",
        "Acute D12",
        "Acute D28",
        "Acute D84",
    ],
    (-1.5, 2.45),
    [-1, 0, 1, 2],
    "Adjusted β",
    clr=[RED] * 2 + [TEAL] * 3 + [BLUE] * 3,
)
a = fig.panel("L", (0, 141, 61, 58), "Ileal RNA sources", (18, 13, 3.5, 10.5))
genes = ["CXCL9", "CXCL10", "S100A12", "CXCL8", "GZMA", "GZMB", "GZMH", "GNLY", "PRF1", "CCL5"]
l = (
    lineages[lineages.tissue == "ileum"]
    .pivot(index="feature", columns="lineage", values="pooled")
    .loc[genes]
)
bottom = 0
for x, c in [(l.MonoMac, LINE["MonoMac"]), (l["T"], LINE["T"]), (1 - l.MonoMac - l["T"], PAL[2])]:
    a.barh(range(10), 100 * x, height=0.88, left=bottom, color=c)
    bottom += 100 * x
a.set(
    yticks=range(10),
    yticklabels=genes,
    xticks=[0, 50, 100],
    xlim=(0, 100),
    ylim=(9.6, -0.6),
    xlabel="Transcript share (%)",
)
a.spines["left"].set_visible(False)
a.tick_params(axis="y", length=0)
a.legend(
    [Patch(color=c, lw=0) for c in [LINE["MonoMac"], LINE["T"], PAL[2]]],
    ["Mo/Mφ", "T", "Other"],
    ncol=3,
    loc="lower right",
    bbox_to_anchor=(1.06, 1),
    borderpad=0.1,
    borderaxespad=0.2,
    columnspacing=0.7,
    handletextpad=0.3,
    handlelength=1.1,
)
a = fig.panel("M", (61, 141, 56, 58), "Ileal enrichment", (11.5, 10, 3, 11))
d = local["IBDverse CD"]
x = d.extra
y = 100 * d.MonoMac_share
a.scatter(x, y, s=16, color=LINE["MonoMac"], lw=0.28, ec=BLUE)
xx = np.linspace(x.min(), x.max(), 50)
a.plot(xx, np.polyval(np.polyfit(x, y, 1), xx), color=BLUE, lw=1.3)
assert st.pearsonr(x, y).pvalue < 0.001
a.text(0.05, 0.96, "r = 0.75\nP < 0.001", transform=a.transAxes, va="top")
a.set(
    xticks=[-1, 0, 1, 2, 3],
    yticks=[0, 10, 20, 30, 40],
    ylim=(-1, 46),
    ylabel="Ileal Mo/Mφ (%)",
    xlabel="Local excess",
)
a = fig.panel("N", (117, 141, 66, 58), "Ileal cell fractions", (20, 10, 4, 11))
t = (
    effects[effects.family == "cell_fraction"]
    .set_index("outcome")
    .loc[["MonoMac_share", "Epithelial_share", "B_share", "T_share", "Plasma_share"]]
    .reset_index()
)
forest(
    a,
    t,
    ["Mo/Mφ", "Epithelial", "B cells", "T cells", "Plasma"],
    (-0.85, 1.48),
    [-0.5, 0, 0.5, 1],
    "Adjusted β",
    clr=BLUE,
)
a = fig.panel("O", (0, 199, 58, 48), "Effector transfer", (14, 9, 3, 11))
forest(a, hold.iloc[:4], short[:4], (-0.25, 0.35), [-0.2, 0, 0.2], "MAE gain (SD)", "delta", TEAL)
a = fig.panel("P", (58, 199, 59, 48), "Serum adjustment", (21, 9, 3, 11))
t = effects[
    (effects.outcome == "pathology")
    & effects.family.isin(["intestinal_activity", "IPSS_adjusted", "restricted"])
]
forest(
    a,
    t,
    ["CD", "CD + IPSS", "CD biopsy", "UC", "UC + IPSS", "UC biopsy"],
    (-0.05, 1.86),
    [0, 0.5, 1, 1.5],
    "Histology β",
    clr=[TEAL, PURPLE, RED] * 2,
)
a = fig.panel("Q", (117, 199, 66, 48), "Histology transfer", (24, 9, 3, 11))
forest(
    a,
    hold.iloc[4:],
    ["CD Berlin", "CD Erlangen", "UC Berlin", "UC Erlangen"],
    (-0.55, 1.8),
    [-0.5, 0, 0.5, 1, 1.5],
    "MAE gain (points)",
    "delta",
    TEAL,
)
fig.save()
issues, docs, images = qa_pdf.audit("S34", fig.dir.parent)
qa_pdf.table(D / "qa.tsv", ["doc", "level", "check", "details"], issues)
qa_pdf.table(
    D / "fonts.tsv",
    ["doc", "characters", "fonts", "min_size", "max_size", "images", "min_dpi", "margin_pt"],
    docs,
)
print(issues[:40])
