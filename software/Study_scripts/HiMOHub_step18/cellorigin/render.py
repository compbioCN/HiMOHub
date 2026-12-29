from himofig import *
import qa_pdf
from scipy import stats as st
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Rectangle, Patch
from matplotlib.lines import Line2D

D = Path(__file__).resolve().parent
A = D.parents[1] / "HiMOHub_step17"
fig = Page("F4", 247)


def read(k):
    return pd.read_table(D / "public" / (k + ".tsv"))


def stars(p):
    return "***" if p < 0.001 else "**" if p < 0.01 else "*" if p < 0.05 else ""


def forest(a, w, lab, coef, xlim, xticks, xlab, color=PURPLE, show=True):
    a.axvline(0, lw=0.65, color="black", ls=":")
    for j, r in enumerate(w.itertuples()):
        x = getattr(r, coef)
        c = color[j] if isinstance(color, list) else color
        a.plot([r.lo, r.hi], [j, j], lw=1.4, c=c)
        a.scatter(x, j, s=21, fc=c, lw=0.4, ec="white", zorder=3)
        if show and r.q < 0.05:
            u = (xlim[1] - xlim[0]) * 0.025
            a.text(
                r.hi + u if x > 0 else r.lo - u,
                j + 0.17,
                stars(r.q),
                ha="left" if x > 0 else "right",
                va="center",
            )
    a.set(
        yticks=np.arange(len(lab)),
        yticklabels=lab,
        ylim=(len(lab) - 0.4, -0.6),
        xlim=xlim,
        xticks=xticks,
        xlabel=xlab,
    )
    a.tick_params(axis="y", length=0, pad=3)
    a.spines["left"].set_visible(False)


def stack(a, w, cols, ticks, xlab):
    off = 0
    for c, x in zip(cols, w):
        a.barh(np.arange(len(ticks)), x, left=off, height=0.82, color=c)
        off = off + x
    a.tick_params(axis="y", length=0)
    a.spines["left"].set_visible(False)
    a.set(yticks=range(len(ticks)), yticklabels=ticks, ylim=(len(ticks) - 0.5, -0.5), xlabel=xlab)


def leg(a, names, cols, anchor=(1.06, 1), spacing=0.55):
    a.legend(
        [Patch(color=c, lw=0) for c in cols],
        names,
        loc="lower right",
        bbox_to_anchor=anchor,
        ncol=len(names),
        borderpad=0.08,
        columnspacing=spacing,
        handletextpad=0.3,
        handlelength=1,
    )


def heat(a, w, x, y, v, fmt="%.2f", q=None, div=True):
    cm = LinearSegmentedColormap.from_list(
        "h", ["#93B5D4", "#F9FAFC", "#EC967A"] if div else ["#FBFAFE", "#C7AED5", "#A496D1"]
    )
    for j, r in enumerate(np.asarray(w)):
        for k, f in enumerate(r):
            a.add_patch(
                Rectangle(
                    (k - 0.5, j - 0.5),
                    1,
                    1,
                    lw=0.85,
                    ec="white",
                    fc=cm(float((f / v + 1) / 2 if div else f / v)),
                )
            )
            a.text(
                k,
                j,
                ((fmt % f) + ("" if q is None else stars(q[j, k]))).replace("-", "−"),
                ha="center",
                va="center",
            )
    a.set(
        xlim=(-0.5, len(x) - 0.5),
        ylim=(len(y) - 0.5, -0.5),
        xticks=range(len(x)),
        xticklabels=x,
        yticks=range(len(y)),
        yticklabels=y,
    )
    a.spines[:].set_visible(False)
    a.tick_params(length=0, pad=2)


df = pd.read_pickle(D / "data/values.pkl")
a = fig.panel("A", (0, 0, 58, 51), "Ileal RNA sources", (17.5, 13.5, 3.5, 11))
genes = ["CXCL9", "CXCL10", "S100A12", "CXCL8"]
g = genes + ["GZMA", "GZMB", "PRF1", "CCL5"]
t = (
    read("cd_lineages")
    .query("tissue=='ileum'")
    .pivot(index="feature", columns="lineage", values="pooled")
    .loc[g]
)
c = [LINE["MonoMac"], LINE["T"], PAL[2]]
stack(
    a, [100 * t.MonoMac, 100 * t["T"], 100 * (1 - t.MonoMac - t["T"])], c, g, "Transcript share (%)"
)
a.set(xlim=(0, 100), xticks=[0, 50, 100])
leg(a, ["Mo/Mφ", "T", "Other"], c)
a = fig.panel("B", (58, 0, 56, 51), "Crohn disease (n = 64)", (11, 8, 3, 11))
x = df.extra
y = 100 * df.MonoMac_share
a.scatter(x, y, s=14, c=LINE["MonoMac"], lw=0.25, ec=BLUE)
xx = np.linspace(x.min(), x.max(), 50)
a.plot(xx, np.polyval(np.polyfit(x, y, 1), xx), color=BLUE, lw=1.1)
a.text(0.04, 0.975, "r = 0.75\nP < 0.001", transform=a.transAxes, va="top")
a.set(
    xticks=[-1, 0, 1, 2, 3],
    yticks=[0, 10, 20, 30, 40],
    ylim=(-1.5, 46),
    ylabel="Ileal Mo/Mφ (%)",
    xlabel="Ileal excess",
)
a = fig.panel("C", (114, 0, 69, 51), "Ileal score variation", (25, 8, 3, 11))
colors = [BLUE, GOLD, RED, TEAL]
w = read("variation")
w[["share", "lo", "hi"]] *= 100
names = ["Cell fraction", "RNA depth", "Mo/Mφ RNA", "Other RNA"]
forest(a, w, names, "share", (-15, 75), [0, 20, 40, 60], "Contribution (%)", colors, False)
a = fig.panel("D", (0, 51, 64, 50), "Low blood score (n = 32)", (24, 8, 3, 11))
w = read("components").query("comparison=='Blood low' and gene=='Composite'")
forest(
    a,
    w,
    names + ["Total"],
    "difference",
    (-0.25, 1.9),
    [0, 0.5, 1, 1.5],
    "Ileal gap (SD)",
    colors + [PURPLE],
    False,
)
a = fig.panel("E", (64, 51, 62, 50), "Myeloid contribution", (18, 14, 3, 11))
w = (
    read("fine")
    .query("comparison=='Blood low'")
    .pivot(index="gene", columns="component", values="difference")
    .loc[genes + ["Composite"]]
)
c = [PURPLE, TEAL, GOLD]
stack(
    a,
    [w[k] for k in ["Subtype mixture", "Within subtype", "Sparse subtype"]],
    c,
    genes + ["Overall"],
    "Contribution (SD)",
)
leg(a, ["Mix", "Within", "Sparse"], c, anchor=(1.03, 1))
a.set(xlim=(0, 1), xticks=[0, 0.5, 1])
a = fig.panel("F", (126, 51, 57, 50), "Subtype shifts", (18, 8, 3, 11))
clusters = ["MonoMac." + k for k in ["15", "08", "07", "13", "05"]]
labs = ["CXCL8+", "VCAN+", "CXCL10+", "MRC1+", "C1QA+"]
ef = read("effects")
w = ef.query("family=='Subtypes'").set_index("outcome").loc[clusters]
forest(a, w, labs, "beta", (-1.57, 1.95), [-1, 0, 1], "Adjusted β", BLUE)
a = fig.panel("G", (0, 101, 64, 48), "Myeloid RNA share (%)", (18, 8, 1, 15))
w = (
    read("subtypes")
    .pivot(index="cell", columns="gene", values="myeloid_share")
    .loc[clusters, genes]
)
heat(a, w * 100, genes, labs, 60, fmt="%.0f", div=False)
plt.setp(a.get_xticklabels(), rotation=36, ha="right", rotation_mode="anchor")
a = fig.panel("H", (64, 101, 60, 48), "Distinct gene panels", (16, 8, 3, 11))
w = ef.query("family=='Myeloid programs'").set_index("outcome")
pan = ["S100", "Early", "IFN", "Lipid", "Matrix", "C1Q"]
forest(
    a,
    w.loc[["L_MonoMac_" + k for k in pan]],
    ["S100", "Early", "IFN", "Lipid", "MRC1", "C1Q"],
    "beta",
    (-1.39, 1.97),
    [-1, 0, 1],
    "Adjusted β",
    PURPLE,
)
a = fig.panel("I", (124, 101, 59, 48), "Within macrophages", (12, 8, 2, 12))
w = read("within")
pan = ["S100", "Early", "IFN", "Lipid", "C1Q"]
f = lambda k: w.pivot(index="panel", columns="cluster", values=k).loc[pan].values
heat(a, f("beta"), ["C1QA+\n(n = 54)", "MRC1+\n(n = 51)"], pan, 0.85, q=f("q"))
cs = read("csf_paired").query("population=='MonoMac'")
pr = ["GSE194078", "GSE133028", "GSE138266"]
csx = pd.read_pickle(A / "csf/local.pkl")
for j, k in enumerate(pr):
    t = csx[csx.project == k]
    u = cs[cs.project == k].set_index("feature")
    b = t[t.site == "Blood"].sort_values("pair")
    l = t[t.site == "CSF"].sort_values("pair")
    a = fig.panel("JKL"[j], (61 * j, 149, 61, 48), k + f" (n = {len(b)})", (13, 8, 3, 11))
    for i in range(len(b)):
        a.plot(
            [b.S100.iloc[i], l.S100.iloc[i]],
            [b.C1Q.iloc[i], l.C1Q.iloc[i]],
            color="#AFBAC9",
            lw=0.65,
            zorder=1,
        )
    for v, c, name in [(b, BLUE, "PB" if j == 1 else "PBMC"), (l, RED, "CSF")]:
        a.scatter(v.S100, v.C1Q, s=19, c=c, lw=0.35, edgecolors="white", zorder=2, label=name)
    a.legend(loc="upper right", handlelength=1)
    a.set(
        xlim=(-0.12, 3.8),
        xticks=[0, 1, 2, 3],
        ylim=(-0.11, 2.22),
        yticks=[0, 0.5, 1, 1.5, 2],
        xlabel="S100 score" + stars(u.loc["S100", "q"]),
        ylabel="C1Q score" + stars(u.loc["C1Q", "q"]),
    )
a = fig.panel("M", (0, 197, 63, 50), "FOLR2 in Mo/Mφ", (13, 8, 2, 11))
for j, k in enumerate(pr):
    t = csx[csx.project == k]
    b = t[t.site == "Blood"].sort_values("pair")
    l = t[t.site == "CSF"].sort_values("pair")
    for i in range(len(b)):
        a.plot([j - 0.19, j + 0.19], [b.FOLR2.iloc[i], l.FOLR2.iloc[i]], color="#A0ADBD", lw=0.8)
    for v, c, x in [(b, BLUE, j - 0.19), (l, RED, j + 0.19)]:
        a.scatter([x] * len(v), v.FOLR2, s=14, edgecolors="white", lw=0.3, c=c, zorder=4)
    a.text(j, 0.66, stars(cs[(cs.project == k) & (cs.feature == "FOLR2")].q.iloc[0]), ha="center")
a.set(
    xlim=(-0.5, 2.5),
    xticks=[0, 1, 2],
    xticklabels=["194078", "133028", "138266"],
    ylim=(-0.025, 0.73),
    ylabel="Mean expression",
    xlabel="GSE accession",
)
a = fig.panel("N", (63, 197, 64, 50), "CSF lipid-associated RNA", (15.5, 8, 1, 8))
pan = ["APOE", "APOC1", "TREM2", "GPNMB", "LIPA", "LPL"]
f = lambda k: cs.pivot(index="feature", columns="project", values=k).loc[pan, pr].values
heat(a, f("delta"), [k[3:] for k in pr], pan, 1.15, fmt="%.2f", q=f("q"))
a = fig.panel("O", (127, 197, 56, 50), "CSF effector RNA", (14, 14, 3.5, 11))
w = (
    read("csf_source")
    .query("site=='CSF' and panel=='Effector'")
    .pivot(index="project", columns="lineage", values="share")
    .loc[pr]
)
c = [LINE["T"], LINE["MonoMac"], PAL[2]]
stack(
    a,
    [w["T"] * 100, w.MonoMac * 100, (1 - w.MonoMac - w["T"]) * 100],
    c,
    [k[3:] for k in pr],
    "RNA share (%)",
)
leg(a, ["T", "Mo/Mφ", "Other"], c)
a.set(xlim=(0, 100), xticks=[0, 50, 100])
fig.save()
issues, docs, images = qa_pdf.audit("F4", fig.dir.parent)
qa_pdf.table(D / "qa.tsv", ["doc", "level", "check", "details"], issues)
qa_pdf.table(
    D / "fonts.tsv",
    ["doc", "characters", "fonts", "min_size", "max_size", "images", "min_dpi", "margin_pt"],
    docs,
)
print(issues[:25])
