from himofig import *
import scipy.stats as st
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
from extract import read

p = Page("F10", 247)
fig = p.fig
box = p.panel
l = ["MonoMac", "Epithelial", "Fibroblast", "Endothelial", "T", "B", "Mural"]
shorts = ["MNP", "Epi", "Fib", "EC", "T", "B", "MC"]
names = ["MNP", "Epithelial", "Fibroblast", "Endothelial", "T cell", "B cell", "Mural"]


def heat(a, df, xx, yy, cb, xlab, ylab):
    z = df.r.unstack().reindex(index=yy, columns=xx)
    q = df.q.unstack().reindex(index=yy, columns=xx)
    im = a.imshow(
        z,
        cmap=LinearSegmentedColormap.from_list(
            "corr", [BLUE, "#A2CBE7", "#FFFFFF", "#F5C79E", RED]
        ),
        vmin=-0.6,
        vmax=0.6,
        aspect="auto",
    )
    a.set_facecolor("#EAEFF2")
    for sp in a.spines.values():
        sp.set_visible(False)
    a.set_xticks(range(len(xx)), xlab, rotation=45, ha="right", rotation_mode="anchor")
    a.set_yticks(range(len(yy)), ylab)
    a.tick_params(length=0, pad=2)
    y, x = np.where(q < 0.05)
    a.scatter(x, y, s=9, c="black")
    bar = fig.colorbar(im, cax=p.sub(cb), ticks=[-0.6, 0, 0.6])
    bar.ax.set_title("r", size=9)
    bar.outline.set_visible(False)


def link(df):
    mask = ((df.A == "PF068") & (df.B == "PF001")) | ((df.A == "PF001") & (df.B == "PF068"))
    f = df.loc[mask].copy()
    rev = f.A.eq("PF001")
    f.loc[rev, ["left", "right"]] = f.loc[rev, ["right", "left"]].values
    return f.set_index(["left", "right"])


def key(a, ls, cs, h=1.04, size=9):
    a.legend(
        [Line2D([], [], linestyle="None", marker="o", markersize=5, color=c) for c in cs],
        ls,
        bbox_to_anchor=(0.5, h),
        loc="lower center",
        ncol=len(ls),
        fontsize=size,
        handlelength=0.7,
        columnspacing=0.8,
        borderaxespad=0,
        borderpad=0,
    )


def bar(a, y, x, lo, hi, c, sig=True):
    a.plot([lo, hi], [y, y], color=c, linewidth=1.25)
    a.plot(x, y, "o", ms=4.3, mfc=c if sig else "white", mec=c, markeredgewidth=1.1)


def frame(a, labels, lim, ticks, xlab, height=0.6, zero=True):
    a.set_ylim(len(labels) - 1 + height, -height)
    a.set_yticks(range(len(labels)), labels)
    a.tick_params(axis="y", length=0, pad=2)
    a.set_xlim(*lim)
    a.set_xticks(ticks)
    a.set_xlabel(xlab)
    a.spines["left"].set_visible(False)
    if zero:
        a.axvline(0, color="black", ls=":", lw=0.65)
    for i in range(0, len(labels), 2):
        a.axhspan(i - 0.5, i + 0.5, color="#F1F5F8", zorder=-1)


a = box("A", (0, 0, 60, 61), "Cross-lineage coupling", (14, 9, 12, 15))
heat(
    a,
    link(read("cell_meta.tsv")),
    l,
    l[:4] + l[6:],
    [50, 15, 2, 23],
    shorts,
    shorts[:4] + shorts[6:],
)
a.set_xlabel("Immediate early")
a.set_ylabel("Vascular")
a = box("B", (60, 0, 59, 61), "Matched donor profiles", (13, 9, 4, 12))
d = read("paired_dots.tsv").query('partner=="Epithelial"')
a.scatter(d.M, d.E, s=6, c=BLUE, alpha=0.45, lw=0)
x = np.array([-2.25, 2.6])
a.plot(x, np.polyval(np.polyfit(d.M, d.E, 1), x), color=RED, lw=1.6)
a.set(
    xlim=(-3.1, 3.1),
    ylim=(-3.15, 3.85),
    xticks=[-2, 0, 2],
    yticks=[-2, 0, 2],
    xlabel="MNP vascular",
    ylabel="Epithelial early",
)
a.text(0.04, 0.96, "r = 0.39, q = 0.00074", va="top", transform=a.transAxes)
a.text(0.96, 0.04, "n = 605", ha="right", va="bottom", transform=a.transAxes)
a = box("C", (119, 0, 64, 61), "Myeloid gene partners", (19, 9, 12, 15))
f = (
    read("branch_tests.tsv")
    .query('mode=="Basic" and arm=="Cytokine"')
    .set_index(["myeloid", "partner"])
)
g = ["ICAM1", "TNFAIP3", "TNFAIP2", "BIRC3", "PLAUR"]
heat(a, f, l[1:], g, [173, 15, 2, 23], shorts[1:], g)
a.set_xlabel("Cytokine response")
a = box("D", (0, 61, 60, 63), "Early response arms", (20, 14, 4, 12))
b = read("branch_tests.tsv").query('mode=="Basic" and myeloid=="Vascular"')
frame(a, names[1:], (-0.1, 0.7), [0, 0.3, 0.6], "Partial correlation")
for j, o in enumerate(l[1:]):
    for h, (k, c) in enumerate([("Cytokine", RED), ("Early TF", BLUE)]):
        t = b[(b.partner == o) & (b.arm == k)].iloc[0]
        bar(a, j + (h - 0.5) * 0.36, t.r, t.lo, t.hi, c, t.q < 0.05)
key(a, ["Cytokines", "TFs"], [RED, BLUE])
a = box("E", (60, 61, 59, 63), "Bulk expression", (14, 14, 4, 12))
d = read("bulk_tests.tsv").query('adj=="Basic" and partner=="Early"')
xk = ["Tissues", "Lung", "Skin", "Colon", "Blood"]
frame(a, ["Local"] + xk[1:], (-0.14, 0.97), [0, 0.4, 0.8], "Correlation")
for j, o in enumerate(xk):
    for h, (k, c) in enumerate([("case", PURPLE), ("ref", TEAL)]):
        t = d[(d.region == o) & (d.group == k)].iloc[0]
        bar(a, j + (h - 0.5) * 0.36, t.r, t.lo, t.hi, c, t.q < 0.05)
key(a, ["Cases", "Controls"], [PURPLE, TEAL])
a = box("F", (119, 61, 64, 63), "Within-diagnosis contrast", (16, 16, 4, 11))
d = read("compartment_dx.tsv").query('group=="case" and adj=="Basic" and partner=="Early"').copy()
d["label"] = [
    "RA",
    "SjD",
    "SSc",
    "DM",
    "AAV",
    "CD",
    "Asthma",
    "COPD",
    "Rhinitis",
    "PsO",
    "AD",
    "HS",
    "Sepsis",
]
d = d.sort_values("r_local", ascending=False)
frame(a, d.label.tolist(), (0.05, 0.95), [0.2, 0.5, 0.8], "Correlation", height=0.5, zero=False)
for i, t in enumerate(d.itertuples()):
    a.plot([t.r_blood, t.r_local], [i, i], color="#B1C5D0", lw=1.6)
    a.plot(t.r_local, i, "o", ms=4, c=RED)
    a.plot(t.r_blood, i, "o", ms=4, c=BLUE)
key(a, ["Local", "Blood"], [RED, BLUE], 1.143)
a.text(0.5, 1.009, "P = 0.000064", transform=a.transAxes, ha="center", va="bottom")
d = read("trial_scores.tsv").query('visit=="change" and arm=="active"')
colors = dict(Ixe=TEAL, Bro=PURPLE, Sec=BLUE, UC=RED, CD=GOLD)
for letter, col, title, group in [
    ("G", 0, "Psoriatic skin", ["Bro", "Sec", "Ixe"]),
    ("H", 60, "Intestinal biopsies", ["UC", "CD"]),
]:
    a = box(letter, (col, 124, 59, 61), title, (13, 14, 4, 12))
    a.axhline(0, ls=":", color="black", lw=0.6)
    a.axvline(0, ls=":", color="black", lw=0.6)
    for k in group:
        u = d[d.cohort == k]
        x = u.Vascular.values
        y = u["Immediate early"].values
        a.scatter(x, y, c=colors[k], s=11, alpha=0.8, lw=0)
        g = np.quantile(x, [0.03, 0.97])
        a.plot(g, np.polyval(np.polyfit(x, y, 1), g), color=colors[k], lw=1.6)
    a.set(
        xlim=(-5.2, 3.35),
        ylim=(-5.45, 3.4),
        xticks=[-4, -2, 0, 2],
        yticks=[-4, -2, 0, 2],
        xlabel="Vascular change",
        ylabel="Early change",
    )
    key(a, group, [colors[k] for k in group], 1.05)
a = box("I", (119, 124, 64, 61), "Paired changes", (20, 14, 4, 12))
co = ["Bro", "Sec", "Ixe", "UC", "CD"]
t = read("trial_corr.tsv").query('visit=="change" and program=="Immediate early"')
frame(a, co + ["Pooled"], (-0.1, 1), [0, 0.4, 0.8], "Rank correlation")
for j, k in enumerate(co):
    for h, o in enumerate(["active", "placebo"]):
        r = t[(t.arm == o) & (t.cohort == k)]
        if not len(r):
            continue
        s = r.iloc[0]
        l1, h1 = np.tanh(np.arctanh(s.r) + np.array([-1, 1]) * 1.96 / np.sqrt(s.n - 3))
        bar(a, j + (h - 0.5) * 0.37, s.r, l1, h1, PURPLE if h == 0 else TEAL, s.q < 0.05)
b = read("tx_meta.tsv").query('visit=="change" and program=="Immediate early"').iloc[0]
bar(a, 5, b.r, b.lo, b.hi, PURPLE)
a.text(
    0.23,
    5,
    "q = 0.0046",
    ha="center",
    va="center",
    bbox=dict(facecolor="white", edgecolor="none", pad=0.2),
)
key(a, ["Active", "Placebo"], [PURPLE, TEAL])
a = box("J", (0, 185, 60, 62), "Treatment trajectories", (11, 14, 4, 12))
t = read("tx_change.tsv").query('arm=="active"')
frame(a, co, (-2.15, 0.3), [-2, -1, 0], "Change (SD)")
for j, k in enumerate(co):
    for h, o in enumerate(["Vascular", "Immediate early"]):
        s = t[(t.cohort == k) & (t.program == o)].iloc[0]
        bar(a, j + (h - 0.5) * 0.36, s["mean"], s.lo, s.hi, BLUE if h == 0 else RED, s.q < 0.05)
key(a, ["Vascular", "Early"], [BLUE, RED])
a = box("K", (60, 185, 59, 62), "Relative shift", (10, 14, 4, 12))
t = read("tx_shifts.tsv")
frame(a, co, (-0.96, 1.5), [-0.5, 0, 0.5, 1], "Vascular minus early (SD)")
for j, k in enumerate(co):
    for h, o in enumerate(["active", "placebo"]):
        r = t[(t.arm == o) & (t.cohort == k)]
        if not len(r):
            continue
        s = r.iloc[0]
        bar(a, j + (h - 0.5) * 0.37, s["shift"], s.lo, s.hi, PURPLE if h == 0 else TEAL, s.q < 0.05)
key(a, ["Active", "Placebo"], [PURPLE, TEAL])
for j, label, x in [(0, "0.0010", -0.49), (1, "0.0040", -0.49), (3, "0.0063", 1.02)]:
    a.text(x, j - 0.19, "q = " + label, ha="center", va="center")
a = box("L", (119, 185, 64, 62), "Placebo comparison", (12, 14, 4, 12))
t = read("tx_drug.tsv")
frame(a, ["Sec", "UC", "CD"], (-2, 0.6), [-2, -1, 0], "Active minus placebo (SD)")
for j, k in enumerate(["Sec", "UC", "CD"]):
    for h, o in enumerate(["Vascular", "Immediate early"]):
        s = t[(t.cohort == k) & (t.program == o)].iloc[0]
        bar(a, j + (h - 0.5) * 0.36, s["diff"], s.lo, s.hi, BLUE if h == 0 else RED, s.q < 0.05)
key(a, ["Vascular", "Early"], [BLUE, RED])
a.text(-1.06, 0.44, "q = 0.0055", ha="center", va="top")
p.save()
