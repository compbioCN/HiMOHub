from groups import K, U
from himofig import *
import scipy.stats as st
from matplotlib.lines import Line2D


def rd(n):
    return pd.read_table(n + ".tsv", dtype={"dx": str, "idx": str})


def qlabel(v):
    return "q < 0.001" if v < 0.001 else "q = %.3f" % v


def tiny(v):
    return "<0.001" if v < 0.001 else "%.3f" % v


def line(a, x, y, c):
    x = np.array(x)
    y = np.array(y)
    m, b = np.polyfit(x, y, 1)
    t = np.linspace(x.min(), x.max(), 100)
    e = (
        st.t.ppf(0.975, len(x) - 2)
        * (np.sum((y - (m * x + b)) ** 2) / (len(x) - 2)) ** 0.5
        * np.sqrt(1 / len(x) + (t - x.mean()) ** 2 / np.sum((x - x.mean()) ** 2))
    )
    a.scatter(x, y, s=10, ec="white", lw=0.2, c=c, alpha=0.77)
    a.fill_between(t, m * t + b - e, m * t + b + e, color=c, alpha=0.12, linewidth=0)
    a.plot(t, m * t + b, color=c, lw=1.35)


def key(a, txt, colors, x=0.5, y=1.02):
    handles = [
        Line2D([0], [0], marker="o", color=c, linestyle="None", markersize=5, label=n)
        for n, c in zip(txt, colors)
    ]
    a.legend(
        handles=handles,
        ncol=len(txt),
        handlelength=0.65,
        columnspacing=1,
        loc="lower center",
        bbox_to_anchor=(x, y),
        borderaxespad=0,
        borderpad=0,
    )


def hybrid(a):
    a.axvline(0, zorder=-1, c="#aab6c1", lw=0.6)
    a.spines["left"].set_visible(False)
    a.tick_params(axis="y", length=0)


def pairplot(a, x, cols, lab, sl):
    hybrid(a)
    y = np.arange(len(x))
    a.hlines(y, x[cols[0]], x[cols[1]], lw=1.3, color="#9ca6af", zorder=1)
    for k, c in zip(cols, [BLUE, RED]):
        a.scatter(x[k], y, s=23, c=c, zorder=3, ec="white", lw=0.35)
    a.set_yticks(y, lab)
    a.set_xlim(-1, 1)
    a.set_xticks([-1, -0.5, 0, 0.5, 1], ["−1", "−0.5", "0", "0.5", "1"])
    a.set_ylim(len(x) - 0.5, -0.5)
    a.set_xlabel(sl)


p = Page("F9", 237)
ds = rd("site_pairs").query("program==@U and axis=='Load'").sort_values("delta", ascending=False)
a = p.panel("A", (0, 0, 88, 70), "Cytotoxic lymphocyte activity", (16, 13, 5, 11))
pairplot(a, ds, ["Blood", "Local"], ds.dx.map(K), "Correlation with IFN + S100")
key(a, ["Blood", "Local"], [BLUE, RED], 0.29, 1.03)
a.text(0.936, 1.035, "q < 0.001", va="bottom", ha="right", transform=a.transAxes)
s = rd("summary")
a = p.panel("B", (88, 0, 95, 70), "Local versus blood correlations", (34, 13, 15, 11))
rlist = [
    (U, "Load", "IFN + S100"),
    (U, "S100", "S100"),
    (U, "IFN", "IFN"),
    (U, "Balance", "IFN − S100"),
    ("T lineage markers", "Load", "T lineage"),
    ("Effector genes", "Load", "Effector genes"),
    ("T-adjusted effector", "Load", "Adjusted effector"),
]
hybrid(a)
for i, (target, axis, label) in enumerate(rlist):
    x = s.query("program==@target and axis==@axis").iloc[0]
    c = PURPLE if i < 4 else TEAL
    a.plot([x.lo, x.hi], [i, i], color=c)
    a.scatter(x.delta, i, c=c, s=24)
    a.text(1.05, i, tiny(x.q_p), ha="left", va="center", transform=a.get_yaxis_transform())
a.set_xlim(-0.48, 1.16)
a.set_ylim(6.52, -0.55)
a.set_yticks(range(len(rlist)), [t[2] for t in rlist])
a.axhline(3.5, color="#c6cdd2", lw=0.6)
a.set_xticks([-0.4, 0, 0.4, 0.8, 1.2])
a.set_xlabel("Difference in r (95% CI)")
a.text(-0.03, 1.04, "Axis or gene set", transform=a.transAxes, ha="right")
a.text(1.16, 1.04, "q", ha="center", transform=a.transAxes, style="italic")
a.text(0.46, 1.04, "11 diseases", transform=a.transAxes, ha="center")
h = rd("paired_cells")
s = rd("cell_correlation").query("model=='Unadjusted'")
for k, site, c, t, x in [("C", "blood", BLUE, "Blood", 0), ("D", "ileum", RED, "Ileum", 54)]:
    a = p.panel(k, (x, 70, 54, 55), t + "  (n = 64)", (11 if x else 13, 12, 3, 11))
    r = s[(s.site == site) & (s.feature == "Cytotoxic")].iloc[0]
    v = h[h.site == site]
    line(a, v.Load, v.Cytotoxic, c)
    a.set_xlim(-2.4, 3.9)
    a.set_ylim(-3.95, 2.65)
    a.set_xticks([-2, 0, 2])
    a.set_yticks([-3, -2, -1, 0, 1, 2])
    a.set_xlabel("IFN + S100 (z)")
    if k == "C":
        a.set_ylabel("Cytotoxic score (z)")
    a.text(0.5, 1.06, "r = %.2f, " % r.r + qlabel(r.q), ha="center", transform=a.transAxes)
a = p.panel("E", (108, 70, 75, 55), "Paired Crohn disease donors", (28, 12, 5, 11))
sel = ["T fraction", "Myeloid fraction", "T lineage", "Effector", "T cytotoxic", "T effector"]
x = s.pivot(index="feature", columns="site", values="r").loc[sel]
pairplot(
    a,
    x,
    ["blood", "ileum"],
    ["T fraction", "MNP fraction", "T lineage", "Effector", "T cytotoxic", "T effector"],
    "r with IFN + S100",
)
key(a, ["Blood", "Ileum"], [BLUE, RED], 0.40, 1.04)
h = rd("mucosa_participants").query("model=='Lineage'")
s = rd("mucosa_correlation")
for k, feat, t, x in [("F", "T lineage", "T lineage", 0), ("G", "Effector", "Effector genes", 54)]:
    a = p.panel(k, (x, 125, 54, 55), t, (13 if x == 0 else 10, 12, 3, 11))
    for dx, c in zip(["CD", "UC"], [TEAL, PURPLE]):
        v = h.query("dx==@dx")
        line(a, v.Load, v[feat], c)
    a.set_xlim(-2.65, 4.5)
    a.set_xticks([-2, 0, 2, 4])
    a.set_xlabel("IFN + S100 (z)")
    if k == "F":
        a.set_ylabel("Residual score (z)")
    key(a, ["CD", "UC"], [TEAL, PURPLE], 0.5, 1.05)
a = p.panel("H", (108, 125, 75, 55), "Mucosa by lineage adjustment", (24, 12, 15, 11))
hybrid(a)
for i, (feat, m) in enumerate(
    [
        ("Cytotoxic", "Clinical"),
        ("Cytotoxic", "Lineage"),
        ("T lineage", "Lineage"),
        ("Effector", "Lineage"),
    ]
):
    for j, (dx, c) in enumerate(zip(["CD", "UC"], [TEAL, PURPLE])):
        x = s.query("dx==@dx and model==@m and feature==@feat").iloc[0]
        ii = 2 * i + j
        a.plot([x.lo, x.hi], [ii, ii], color=c)
        a.scatter(x.r, ii, c=c, s=15)
        a.text(1.04, ii, tiny(x.q), ha="left", va="center", transform=a.get_yaxis_transform())
a.set_yticks([0.5, 2.5, 4.5, 6.5], ["Cytotoxic", "Adjusted", "T lineage", "Effector"])
a.set_ylim(7.45, -0.55)
a.set_xlim(-0.85, 0.85)
a.set_xticks([-0.5, 0, 0.5])
a.set_xlabel("Partial r (95% CI)")
a.text(1.15, 1.05, "q", transform=a.transAxes, ha="center", style="italic")
key(a, ["CD", "UC"], [TEAL, PURPLE], 0.43, 1.05)
s = rd("trial_correlation").query("model=='Arm' and feature=='Cytotoxic'").set_index("series")
a = p.panel("I", (0, 180, 107, 57), "Paired changes during treatment", (36, 12, 16, 11))
hybrid(a)
series = ["CD", "UC", "Ixe", "Sec", "Bro"]
labs = ["CD, week 8", "UC, week 6", "PsO, week 4", "PsO, week 12", "PsO, week 12"]
for i, (j, c) in enumerate(zip(series, [TEAL, PURPLE, GOLD, GOLD, GOLD])):
    x = s.loc[j]
    a.plot([x.lo, x.hi], [i, i], color=c)
    a.scatter(x.r, i, c=c, s=25)
    a.text(1.05, i, tiny(x.q), ha="left", va="center", transform=a.get_yaxis_transform())
a.set_yticks(range(5), ["Ustekinumab", "Golimumab", "Ixekizumab", "Secukinumab", "Brodalumab"])
a.set_ylim(4.45, -0.45)
a.set_xlim(-0.43, 0.97)
a.set_xticks([-0.4, 0, 0.4, 0.8])
a.set_xlabel("Change correlation (95% CI)")
a.text(1.15, 1.04, "q", ha="center", transform=a.transAxes, style="italic")
key(a, ["CD", "UC", "PsO"], [TEAL, PURPLE, GOLD], 0.43, 1.04)
h = rd("trial_participants").query('series=="CD"')
a = p.panel("J", (107, 180, 76, 57), "Ileum at week 8  (n = 106)", (14, 12, 4, 11))
for j, c in [(1, TEAL), (0, PURPLE)]:
    v = h[h.active == j]
    line(a, v.Load, v.Cytotoxic, c)
a.set_xlabel("Δ IFN + S100")
a.set_ylabel("Δ Cytotoxic score")
key(a, ["Ustekinumab", "Placebo"], [TEAL, PURPLE], 0.5, 1.05)
p.save()
