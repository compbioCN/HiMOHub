from project import *
from himofig import *
from matplotlib.colors import LinearSegmentedColormap
import qa_pdf

sheet = Page("S36", height=245)


def tab(key):
    return read(P / (key + ".tsv"))


def pan(k, box, title, margin):
    return sheet.panel(k, box, title, margin)


def txt(a, x, y, s, **kw):
    return a.text(x, y, s, transform=a.transAxes, **kw)


def mark(a, tau=0):
    a.axvline(tau, color="#7898B3", lw=0.78, zorder=0)


def forest(a, z, i, col, key="rho", symbol="o", star=False):
    x = getattr(z, key)
    a.errorbar(
        x,
        i,
        xerr=[[x - z.lo], [z.hi - x]],
        fmt=symbol,
        capsize=1.6,
        color=col,
        elinewidth=1,
        markeredgewidth=0.68,
        markersize=3.7,
    )
    if star and z.q < 0.05:
        s = 1 if x > 0 else -1
        a.annotate(
            "*",
            xy=(z.hi if s > 0 else z.lo, i),
            xytext=(s * 3.9, -1.3),
            textcoords="offset points",
            weight="bold",
            ha="center",
            va="center",
        )


def reg(a, x, y, c):
    a.scatter(x, y, s=10, linewidths=0.29, edgecolor="white", c=c, alpha=0.82)
    p = np.polyfit(x, y, 1)
    q = np.linspace(min(x), max(x))
    a.plot(q, np.polyval(p, q), color="k", lw=0.85)


def categorical(a, labels):
    a.set_yticks(range(len(labels)), labels)
    a.set_ylim(len(labels) - 0.4, -0.6)
    a.tick_params(axis="y", length=0)


def legend(a, colors, names, y=1.06):
    handles = [
        mpl.lines.Line2D([], [], marker="o", linestyle="none", color=c, markersize=4.2)
        for c in colors
    ]
    a.legend(
        handles,
        names,
        loc="lower center",
        bbox_to_anchor=(0.5, y),
        ncol=len(names),
        handlelength=0.6,
        handletextpad=0.3,
        columnspacing=0.75,
        borderpad=0,
        borderaxespad=0,
    )


# Unsupervised cross-lineage discovery
cmap = LinearSegmentedColormap.from_list("bwr", [BLUE, "white", RED])
a = pan("A", (0, 0, 69, 65), "T cells and myeloid RNA", (21, 14, 6, 14))
z = tab("covariance").set_index("T")
o = ["IFN-high", "Cytotoxic", "Treg", "GZMK", "Naive-like", "MAIT-like", "Memory"]
z = z.loc[o, ["IFN", "Matrix", "S100", "Early", "Stress"]]
m = a.pcolormesh(np.arange(6) - 0.5, np.arange(8) - 0.5, z.values, cmap=cmap, vmin=-0.8, vmax=0.8)
a.invert_yaxis()
a.set_xticks(range(5), z.columns, rotation=43, ha="right", rotation_mode="anchor")
a.set_yticks(range(7), o)
a.tick_params(length=0)
for s in a.spines.values():
    s.set_visible(False)
for i in np.arange(0.5, 6):
    a.axhline(i, color="white", lw=0.8)
for i in np.arange(0.5, 4):
    a.axvline(i, color="white", lw=0.8)
cax = sheet.sub((26, 8.7, 30, 2.6))
cb = sheet.fig.colorbar(m, cax=cax, orientation="horizontal", ticks=[-0.8, 0, 0.8])
cb.outline.set_visible(False)
cax.xaxis.set_ticks_position("top")
cax.tick_params(length=0, pad=1)
# Shift color legend to avoid header clipping
cax.set_position([25 / sheet.w, 1 - 13.3 / sheet.h, 32 / sheet.w, 1.9 / sheet.h])
b = pan("B", (69, 0, 49, 65), "Shared axes", (13, 14, 3, 12))
z = tab("spectrum")
b.bar(z["rank"], z.value, color=[RED] + [PAL[15]] * 4, width=0.67)
b.plot(z["rank"], z.null95, "ko--", lw=0.8, ms=3)
b.set(
    xlim=(0.45, 5.55),
    ylim=(0, 1.45),
    xticks=range(1, 6),
    xlabel="Axis",
    ylabel="Singular value",
    yticks=[0, 0.5, 1],
)
txt(b, 0.35, 0.83, "q = 0.001", ha="left")
b.legend(
    [mpl.lines.Line2D([], [], color="k", ls="--", lw=0.9, marker="o", ms=3)],
    ["Null 95th"],
    loc="lower center",
    bbox_to_anchor=(0.5, 1.02),
    handlelength=1.5,
    borderpad=0,
)
c = pan("C", (118, 0, 65, 65), "Disease holdouts", (20, 8, 5, 12))
z = (
    tab("replication")
    .query("test=='Coupling'")
    .set_index("cohort")
    .loc[
        [
            "JDM",
            "Sepsis",
            "RA I",
            "RA II",
            "PD",
            "SjD",
            "SSc",
            "IPF",
            "MASLD",
            "SLE",
            "Child SLE",
            "CD",
        ]
    ]
)
mark(c)
c.axhspan(8.5, 11.55, color="#EEF4FA", zorder=-1)
categorical(c, z.index)
for j, r in enumerate(z.itertuples()):
    forest(c, r, j, RED if r.model == "Test" else BLUE, star=True)
c.set(xlim=(-0.6, 1.18), xticks=[-0.5, 0, 0.5, 1], xlabel="Correlation")
# Validation within disease and anatomical location
points = pd.read_pickle("points.pkl")
for k, left, dx, color, title in [
    ("D", 0, "SLE", PURPLE, "SLE"),
    ("E", 45, "CD", TEAL, "Crohn disease"),
]:
    a = pan(k, (left, 65, 45, 57), title, (12, 12, 2, 12))
    u = points[points.cohort == dx]
    reg(a, u["T"], u.Myeloid, color)
    a.set(
        xlim=(-2.65, 5.0),
        ylim=(-2.6, 3.8),
        xticks=[-2, 0, 2, 4],
        yticks=[-2, 0, 2],
        xlabel="T cell score",
        ylabel="Myeloid score",
    )
    txt(a, 0.5, 1.025, "r = %.2f, q < 0.001" % u["T"].corr(u.Myeloid), ha="center", va="bottom")
f = pan("F", (90, 65, 46, 57), "RNA transfer", (17, 13, 3, 12))
t = tab("replication")
t = t[
    t.cohort.isin(["SLE", "CD", "Child SLE"])
    & t.test.isin(["RNA to joint", "RNA to T", "RNA to myeloid"])
]
categorical(f, ["SLE", "Child", "CD"])
for j, k in enumerate(["SLE", "Child SLE", "CD"]):
    for l, (w, col) in enumerate(
        [("RNA to T", BLUE), ("RNA to myeloid", TEAL), ("RNA to joint", PURPLE)]
    ):
        r = t[(t.cohort == k) & (t.test == w)].iloc[0]
        forest(f, r, j + (l - 1) * 0.22, col, symbol="D" if l == 2 else "o")
f.set(xlim=(-0.12, 1.09), xticks=[0, 0.5, 1], xlabel="Correlation")
legend(f, [BLUE, TEAL, PURPLE], ["T", "M", "Joint"], y=1.02)
g = pan("G", (136, 65, 47, 57), "Spatial decay", (18, 9, 3, 12))
t = (
    tab("spatial")
    .query("contrast=='Distance'")
    .set_index("source")
    .loc[["Skin I", "Skin II", "Gland", "Lung", "Brain", "Synovium", "All affected"]]
)
mark(g)
categorical(g, ["Skin I", "Skin II", "Gland", "Lung", "Brain", "RA", "All"])
for j, r in enumerate(t.itertuples()):
    forest(
        g, r, j, PURPLE if j == 6 else TEAL, key="mean", symbol="D" if j == 6 else "o", star=True
    )
g.set(xlim=(-0.015, 0.155), xticks=[0, 0.05, 0.10], xlabel="Near − far r")
# Transport to patients in separate trials
h = pan("H", (0, 122, 53, 61), "Lupus serology", (15, 15, 4, 13))
t = tab("odds")
mark(h, 1)
categorical(h, ["Axis", "T ratio", "Product"])
for j, m in enumerate(["Joint", "Balance", "cross"]):
    for k, r in enumerate(t[t.model == m].itertuples()):
        forest(h, r, j + (k - 0.5) * 0.28, [BLUE, RED][k], key="odds_ratio", star=True)
legend(h, [BLUE, RED], ["Trial 1", "Trial 2"])
h.set(xlim=(0.5, 2.98), xticks=[1, 2], xlabel="Odds ratio")
cols = LinearSegmentedColormap.from_list("percent", ["#F7FCFE", "#ABDDE4", "#4898BE"])
for ch, x, i in [("I", 53, 1), ("J", 92, 2)]:
    a = pan(ch, (x, 122, 39, 61), "Trial " + str(i), (11, 15, 2, 13))
    q = tab("frozen").query("trial==@i")
    m = q.pivot(index="balance", columns="coupling", values="fraction")
    a.pcolormesh(np.arange(4) - 0.5, np.arange(4) - 0.5, 100 * m, cmap=cols, vmin=0, vmax=65)
    for j in [0.5, 1.5]:
        a.axhline(j, c="white", lw=1)
        a.axvline(j, c="white", lw=1)
    for r in q.itertuples():
        a.text(
            r.coupling - 1,
            r.balance - 1,
            "%.0f%%" % (100 * r.fraction),
            ha="center",
            va="center",
            weight="bold" if r.coupling == r.balance and r.balance != 2 else "normal",
        )
    a.set(
        xticks=range(3),
        xticklabels=[1, 2, 3],
        yticks=range(3),
        yticklabels=[1, 2, 3],
        xlabel="Axis tertile",
        ylabel="T ratio tertile",
    )
    a.tick_params(length=0)
    for s in a.spines.values():
        s.set_visible(False)
    txt(a, 0.5, 1.06, "n = " + str(q.n.sum()), ha="center", va="bottom")
k = pan("K", (131, 122, 52, 61), "Trial 2 serostatus", (19, 11, 3, 13))
q = tab("auc")
for j, r in enumerate(q.itertuples()):
    forest(k, r, j, [BLUE, TEAL, PURPLE, RED, GOLD][j], key="AUC")
categorical(k, ["T ratio", "IFN", "Axis", "Both", "IFN + T"])
k.set(xlim=(0.59, 0.781), xticks=[0.6, 0.7], xlabel="Test AUC")
# Repeated measurements
u = pd.read_pickle("stability.pkl")
for label, x, study, name in [("L", 0, 88885, "Trial 1"), ("M", 44, 88886, "Trial 2")]:
    a = pan(label, (x, 183, 44, 62), name, (12, 13, 2, 14))
    z = u[(u.study == study) & (u.week == 52)]
    reg(a, z.baseline, z.follow, BLUE if study == 88885 else RED)
    a.set(
        xlim=(-3, 2.4),
        ylim=(-3, 2.4),
        xticks=[-2, 0, 2],
        yticks=[-2, 0, 2],
        xlabel="Baseline",
        ylabel="Week 52",
    )
    txt(
        a,
        0.5,
        1.035,
        "r = %.2f, n = %d" % (z.baseline.corr(z.follow), len(z)),
        ha="center",
        va="bottom",
    )
n = pan("N", (88, 183, 49, 62), "Score stability", (13, 16, 3, 14))
t = tab("stability").query("arm!='All' and measure=='Joint'")
categorical(n, ["I 16", "I 52", "II 16", "II 52"])
for j, (k, q) in enumerate(t.groupby(["study", "week"])):
    for l, r in enumerate(q.itertuples()):
        forest(n, r, j + (l - 0.5) * 0.31, [PURPLE, TEAL][l])
n.set(xlim=(0.635, 0.995), xticks=[0.7, 0.8, 0.9], xlabel="Correlation")
legend(n, [PURPLE, TEAL], ["Pbo", "Drug"])
o = pan("O", (137, 183, 46, 62), "Activity change", (14, 16, 3, 14))
q = tab("visits").query("model=='Joint'")
categorical(o, ["PBMC", "Blood"])
mark(o)
for j, (k, a) in enumerate(q.groupby("study", sort=False)):
    for l, r in enumerate(a.itertuples()):
        forest(o, r, j + (l - 0.5) * 0.26, [BLUE, RED][l], key="estimate")
o.set(xlim=(-0.25, 0.30), xticks=[-0.2, 0, 0.2], xlabel="Score change")
legend(o, [BLUE, RED], ["Base", "Adj."])
sheet.save()
issues, docs, images = qa_pdf.audit("S36", sheet.dir.parent)
(H / "checks.json").write_text(
    json.dumps(dict(issues=issues, docs=docs, images=images), indent=2, default=str)
)
print(issues)
