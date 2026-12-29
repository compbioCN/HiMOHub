from himofig import *
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.ticker import FixedLocator
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from scipy import stats
from qa_pdf import audit

D = Path(__file__).resolve().parent / "public"
read = lambda n: pd.read_table(D / ("Bulk_" + n + ".tsv"), dtype={"disease": str})
d = read("associations")
s = read("transfer")
c = read("change")
p = Page("S37", height=246)
keys = [
    ("Early", "S100"),
    ("Early", "IFN"),
    ("IFN", "S100"),
    ("Complement", "S100"),
    ("Complement", "Early"),
    ("Complement", "IFN"),
    ("C1q", "Stroma"),
]
titles = [
    "Early / S100",
    "Early / IFN",
    "IFN / S100",
    "C–M / S100",
    "C–M / Early",
    "C–M / IFN",
    "C1q / stroma",
]
models = ["Source covariates", "Lineage adjusted"]
col = [BLUE, RED]


def select(z, i):
    a, b = keys[i]
    return z[(z.feature == a) & (z.other == b)]


def fdr(x):
    return "<0.001" if x < 0.001 else "%.3f" % x


def theme(ax):
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.tick_params(axis="y", length=0)
    ax.set_ylim(6.55, -1.35)
    ax.set_yticks(range(7), titles)
    ax.axvline(0, color="#8d9cab", lw=0.7, ls="--")
    for j in [2.5, 5.5]:
        ax.axhline(j, color="#d4dfea", lw=0.6)


a = p.panel("A", (0, 0, 94, 61), "Program coupling in bulk tissue", (24, 8, 4, 12))
theme(a)
a.set_xlim(-0.29, 1.18)
a.set_xticks([-0.2, 0, 0.2, 0.4, 0.6, 0.8])
for i in range(7):
    for j, v in enumerate(models):
        t = select(s, i).set_index("model").loc[v]
        x = t.r
        y = i + (j - 0.5) * 0.38
        a.plot([t.lo, t.hi], [y, y], color=col[j], lw=1.2)
        a.plot(x, y, "os"[j], mfc=col[j], mec="white", mew=0.3, ms=4.8)
        if j:
            a.text(1.16, i, fdr(t.q), ha="right", va="center")
a.legend(
    handles=[
        Line2D([], [], marker=m, ls="", color=c1, label=l)
        for c1, m, l in zip(col, "os", ["Base", "Adjusted"])
    ],
    loc="upper left",
    ncol=2,
    columnspacing=0.48,
    handlelength=0.8,
    borderpad=0,
)
a.text(1.16, -0.94, "Adj. q", ha="right", va="center")
a.set_xlabel("Mean correlation (95% CI)")
a = p.panel("B", (94, 0, 89, 61), "Change with lineage adjustment", (24, 8, 3, 12))
theme(a)
a.set_xlim(-1, 0.56)
a.set_xticks([-1, -0.5, 0, 0.5])
rng = np.random.default_rng(15)


def sf(i):
    return select(d, i).pivot(index="block", columns="model", values="r")[models]


for i in range(7):
    t = select(c, i).iloc[0]
    y = i
    a.plot([t.lower, t.upper], [y, y], color=PURPLE, lw=1.55)
    a.plot(t.delta_z, y, "D", mfc=PURPLE, mec="white", mew=0.25, ms=5)
    a.text(0.54, y, fdr(t.q), ha="right", va="center")
a.text(0.54, -0.94, "Paired q", ha="right", va="center")
a.text(-0.97, -0.94, "42 sources", ha="left", va="center")
a.set_xlabel("Change in Fisher z (95% CI)")
for j, i in enumerate([0, 3, 6, 2]):
    x = sf(i)
    a = p.panel(chr(67 + j), (j * 45.75, 61, 45.75, 50), titles[i], (12, 8, 3, 12))
    a.plot([-1, 1], [-1, 1], lw=0.7, color="#596b80", ls="--")
    a.axhline(0, color="#c7ced7", lw=0.55)
    a.axvline(0, color="#c7ced7", lw=0.55)
    ng = select(d, i).drop_duplicates("block").set_index("block").loc[x.index]
    a.scatter(
        x.iloc[:, 0],
        x.iloc[:, 1],
        c=np.where(ng.assay == "array", BLUE, RED),
        s=15,
        alpha=0.82,
        edgecolor="white",
        linewidth=0.3,
    )
    a.set(
        xlim=(-1, 1),
        ylim=(-1, 1),
        xticks=[-1, 0, 1],
        yticks=[-1, 0, 1],
        ylabel="Adjusted r",
        xlabel="Base r",
    )
a = p.panel("G", (0, 111, 95, 135), "Adjusted coupling by tissue", (36, 9, 4, 29))
sites = [
    "Colon",
    "Ileum",
    "Rectum",
    "Intestine_unspecified",
    "Oral_mucosa",
    "Salivary",
    "Bronchus",
    "Lung",
    "Nose",
    "Skin",
    "Glomerulus",
    "Tubulointerstitium",
    "Kidney",
    "Synovium",
    "Muscle",
    "Myocardium",
    "Liver",
]
u = d[d.model == models[1]].copy()
u["z"] = np.arctanh(u.r)
val = np.tanh(
    u.pivot_table(index="site", columns=["feature", "other"], values="z").loc[sites, keys]
)
labels = [t.replace("Intestine_unspecified", "Intestine").replace("_", " ") for t in sites]
n = u.groupby("site").block.nunique().loc[sites]
a.set_yticks(np.arange(len(sites)), ["%s (%d)" % (t, k) for t, k in zip(labels, n)])
pal = LinearSegmentedColormap.from_list("r", [BLUE, "#fbfbfa", RED])
im = a.pcolormesh(
    np.arange(8) - 0.5,
    np.arange(18) - 0.5,
    val.to_numpy(),
    cmap=pal,
    vmin=-1,
    vmax=1,
    linewidth=0,
    edgecolors="face",
    rasterized=False,
)
a.invert_yaxis()
a.set_xticks(range(7), titles, rotation=51, ha="right", rotation_mode="anchor")
a.spines[:].set_visible(False)
a.tick_params(length=0)
for j in [3.5, 5.5, 8.5, 9.5, 12.5]:
    a.axhline(j, color="white", lw=1)
for j in [2.5, 5.5]:
    a.axvline(j, color="white", lw=1)
bar = p.fig.colorbar(
    im, cax=p.sub((6, 237, 43, 2.6)), orientation="horizontal", ticks=[-1, -0.5, 0, 0.5, 1]
)
bar.outline.set_visible(False)
bar.ax.tick_params(length=0, pad=1)
a.text(1.8, -4, "r", ha="center", va="center", transform=a.transData, visible=False)
p.fig.text(52 / 183, 1 - 238.3 / 246, "Adjusted r", va="center")
out = val.copy()
out.columns = titles
out.insert(0, "sources", n)
out.to_csv(D / "Bulk_sites.tsv", sep="\t")
a = p.panel("H", (95, 111, 88, 53), "S100 partners after adjustment", (14, 11, 5, 12))
x = sf(3).iloc[:, 1]
y = sf(0).iloc[:, 1]
a.plot([-1, 1], [-1, 1], lw=0.8, color="#637789", ls="--")
a.axhline(0, color="#c7ced7", lw=0.55)
a.axvline(0, color="#c7ced7", lw=0.55)
a.set(
    xlim=(-1, 1),
    ylim=(-1, 1),
    xticks=[-1, -0.5, 0, 0.5, 1],
    yticks=[-1, -0.5, 0, 0.5, 1],
    ylabel="Early / S100",
    xlabel="C–M / S100",
)
for k, l in enumerate(["Array", "RNA-seq"]):
    keep = (ng.assay == "array") == (k == 0)
    a.scatter(
        x[keep], y[keep], c=col[k], s=20, alpha=0.82, edgecolor="white", linewidth=0.35, label=l
    )
a.legend(loc="lower left", handlelength=0.7, columnspacing=0.8, ncol=2)
a.text(0.01, 1.03, "Δz = 0.56   q = 5.72e−6", ha="left", va="bottom", transform=a.transAxes)
v = pd.read_table("paired/public/coupling.tsv")
for j, (program, title) in enumerate([("Early", "Early / S100"), ("Complement", "C–M / S100")]):
    a = p.panel("IJ"[j], (95, 164 + 41 * j, 88, 41), title, (24, 8, 3, 10))
    a.axvline(0, color="#9daab8", lw=0.65, ls="--")
    names = []
    for i, (_, r) in enumerate(v.loc[v.signal == program].iterrows()):
        names.append(["Psoriasis", "Stable COPD", "Acute COPD", "Crohn disease"][i])
        for k, n in enumerate(["blood_r", "local_r"]):
            y = i + (k - 0.5) * 0.36
            a.plot([r[n + "_lo"], r[n + "_hi"]], [y, y], color=[PURPLE, TEAL][k], lw=1)
            a.plot(r[n], y, "so"[k], ms=4.7, mfc=[PURPLE, TEAL][k], mew=0.35, mec="white")
        a.text(1.67, i, fdr(r.delta_q), ha="right", va="center")
    a.set(
        yticks=range(4),
        yticklabels=names,
        ylim=(3.51, -0.57),
        xlim=(-1, 1.7),
        xticks=[-1, -0.5, 0, 0.5, 1],
    )
    a.spines.left.set_visible(False)
    a.tick_params(axis="y", length=0)
    a.text(1.67, -0.98, "Δr q", ha="right", va="center")
    a.legend(
        handles=[
            Line2D([], [], marker=m, ls="", color=c1, label=l)
            for c1, m, l in zip([PURPLE, TEAL], "so", ["Blood", "Local"])
        ],
        loc="lower left",
        bbox_to_anchor=(0, 1),
        ncol=2,
        columnspacing=0.6,
        handlelength=0.8,
        borderpad=0,
    )
    a.text(1.65, 4.03, "r", ha="right", va="center")
p.save()
print(audit("S37", Path("output"))[0][:12])
