from himofig import *
from base import load, read, H
from matplotlib.lines import Line2D
from matplotlib.colors import LinearSegmentedColormap
import qa_pdf


def local(k):
    return read(H / (k + ".tsv"))


def note(a, x, y, s, ha="center", **kw):
    a.text(x, y, s, ha=ha, va="center", transform=a.transAxes, **kw)


def key(a, labels, cols, x=0.5, y=1.04):
    hs = [
        Line2D([], [], color=c, label=t, ls="none", marker="o", ms=4.8)
        for t, c in zip(labels, cols)
    ]
    a.legend(
        handles=hs,
        loc="lower center",
        bbox_to_anchor=(x, y),
        ncol=len(hs),
        columnspacing=0.65,
        borderaxespad=0,
        handlelength=0.7,
        handletextpad=0.22,
        borderpad=0,
    )


def forest(a, labs, xlim, ticks, xlabel, ys=None):
    a.axvline(0, c="#859DB2", lw=0.65, zorder=-1)
    a.spines.left.set_visible(False)
    a.tick_params(axis="y", length=0, pad=1.8)
    if ys is None:
        ys = np.arange(len(labs))[::-1]
    a.set_yticks(ys, labs)
    a.set_xlim(xlim)
    a.set_xticks(ticks)
    a.set_xlabel(xlabel)
    a.set_ylim(-0.55, max(ys) + 0.6)


def ci(a, y, v, c, field="beta", shape="o", star=False):
    x = v[field]
    a.errorbar(
        x,
        y,
        xerr=[[x - v.lo], [v.hi - x]],
        color=c,
        fmt=shape,
        ms=3.5,
        lw=0.92,
        mew=0.8,
        capsize=1.35,
        zorder=3,
    )
    if star:
        w = np.diff(a.get_xlim())[0]
        a.text(
            v.hi + 0.048 * w if x >= 0 else v.lo - 0.048 * w,
            y - 0.065,
            "*",
            weight="bold",
            ha="center",
            va="center",
        )


def zero(a):
    a.axvline(0, c="#7D90AA", lw=0.65, zorder=0)
    a.axhline(0, c="#7D90AA", lw=0.65, zorder=0)


def ticks(a, L):
    for y in range(0, L, 2):
        a.axhspan(y - 0.485, y + 0.485, color="#EFF4F8", lw=0, zorder=-2)


plot = Page("F6", height=246)
pan = plot.panel
s = local("strict_replication")
x = s[s.within_q < 0.05].copy()
order = [
    "JAK2",
    "STAT3",
    "GSDMB",
    "TRIM31",
    "TRIM31-AS1",
    "HLA-B",
    "NCF4",
    "IL18RAP",
    "ERAP2",
    "BACH2",
]
classes = ["Epithelial", "T", "B", "Plasma", "MonoMac"]
assert set(x.gene) == set(order)
a = pan("A", (0, 0, 64, 67), "CD colocalization", (20, 13, 13, 14))
vals = s.pivot(index="gene", columns="cluster", values="h4").reindex(index=order, columns=classes)
im = a.pcolormesh(
    vals.to_numpy(),
    cmap=LinearSegmentedColormap.from_list("PP", ["#C5E5EE", TEAL, PURPLE]),
    vmin=0.8,
    vmax=1,
    lw=0.45,
    edgecolors="white",
)
a.set_yticks(np.arange(10) + 0.5, order)
a.set_xticks(np.arange(5) + 0.5, ["Epi", "T", "B", "PC", "M/M"], rotation=40, ha="right")
a.set_ylim(10, 0)
a.tick_params(length=0, pad=2)
[q.set_visible(False) for q in a.spines.values()]
for i, g in enumerate(order):
    cl = x.loc[x.gene.eq(g), "cluster"].iloc[0]
    a.scatter(classes.index(cl) + 0.5, i + 0.5, s=13, c="black", lw=0)
bar = plot.sub((53, 18, 2.1, 30))
cb = plot.fig.colorbar(im, cax=bar, ticks=[0.8, 0.9, 1])
cb.outline.set_visible(False)
bar.set_title("H4", fontsize=9, pad=3)
bar.tick_params(length=0, pad=1.3)
a = pan("B", (64, 0, 56, 67), "Ileal expression", (19.3, 13, 3, 14))
forest(a, order, (-3.16, 1.98), [-3, -1, 1], "CD log2 FC")
a.set_ylim(-0.5, 9.5)
ticks(a, 10)
assert [item.get_text() for item in a.get_yticklabels()] == order
key(a, ["IBDverse A", "B"], [BLUE, RED], 0.42)
fx = local("strict_effect").merge(x[["gene", "cluster"]], on=["gene", "cluster"])
for j, g in enumerate(order):
    for k, (p, c) in enumerate([("0e5c75", BLUE), ("5e9d99", RED)]):
        v = fx[(fx.gene == g) & (fx.panel == p)].iloc[0]
        ci(a, 9 - j + 0.174 - k * 0.348, v, c, "effect")
a = pan("C", (120, 0, 63, 67), "Lineage contrasts", (14, 12, 4, 13))
z = (
    local("interactions")
    .query("response=='Difference'")
    .pivot(index=["gene", "lineage_A", "lineage_B"], columns="cohort", values="beta")
    .dropna()
    .reset_index()
    .merge(local("interaction_tests"))
)
assert len(z) == 65
zero(a)
a.scatter(z["IBDverse A"], z["IBDverse B"], s=20, c="#89B4CB", ec="white", lw=0.32)
zz = z[z.q < 0.05]
a.scatter(zz["IBDverse A"], zz["IBDverse B"], s=30, c=RED, ec="white", lw=0.48, zorder=4)
a.set(
    xlim=(-3, 3.25),
    ylim=(-1.4, 1.65),
    xlabel="IBDverse A",
    ylabel="IBDverse B",
    xticks=[-2, 0, 2],
    yticks=[-1, 0, 1],
)
for gene, xx, yy in [("NCF4", 0.36, -1.04), ("RNASET2", -2.72, 1.23)]:
    v = z[(z.gene == gene) & (z.q < 0.05)].iloc[0]
    a.annotate(
        gene,
        (v["IBDverse A"], v["IBDverse B"]),
        xytext=(xx, yy),
        arrowprops=dict(arrowstyle="-", lw=0.65),
    )
note(a, 0.97, 0.949, "q < 0.05", ha="right")
w = local("paired_lineages")
for j, g in enumerate(["NCF4", "RNASET2"]):
    a = pan("DE"[j], (j * 61, 67, 61, 57), g + " by lineage", (12, 14, 4, 13))
    panels = ["0e5c75", "5e9d99", "a37f85"] if not j else ["0e5c75", "5e9d99", "fe4b89", "8e47ed"]
    names = ["A", "B", "TI"] if not j else ["A", "B", "TI", "Child"]
    lims = [(-1.55, 1.5), (-1.82, 2.7)][j]
    forest(a, names, lims, [-1, 0, 1] if not j else [-1, 0, 1, 2], "CD effect (log2 CPM)")
    key(a, [["M/M", "Epi"][j], "T", "Diff."], [PURPLE, TEAL, "black"])
    for k, p in enumerate(panels):
        d = w[(w.gene == g) & (w.panel == p)]
        for h, (n, c) in enumerate(
            [(["MonoMac", "Epithelial"][j], PURPLE), ("T", TEAL), ("Difference", "black")]
        ):
            ci(
                a,
                len(panels) - 1 - k + 0.256 * (1 - h),
                d[d.response == n].iloc[0],
                c,
                shape="D" if h == 2 else "o",
                star=h == 2 and p in ["0e5c75", "5e9d99", "a37f85"],
            )
a = pan("F", (122, 67, 61, 57), "CA2 in intestinal tissue", (14, 14, 4, 13))
t = load("ibd_genes").query('family=="CA2" and in_model and dx==2.01')
order2 = t.groupby("block").size().sort_values(ascending=False).index
a.axhline(0, c="#7D90A5", lw=0.6)
for j, (name, c) in enumerate([("Colon", BLUE), ("Ileum", RED)]):
    b = t[t.site == name].set_index("block").reindex(order2)
    a.errorbar(
        np.arange(1, 10) + (2 * j - 1) * 0.16,
        b.effect,
        yerr=[b.effect - b.lo, b.hi - b.effect],
        fmt="o",
        c=c,
        lw=0.85,
        ms=3.3,
        capsize=1.2,
    )
for j, k in enumerate(order2):
    b = t[t.block == k].sort_values("site")
    if len(b) == 2:
        a.plot([j + 0.84, j + 1.16], b.effect, color="black", lw=0.5)
a.set(
    xlim=(0.34, 9.66),
    ylim=(-2.65, 2.7),
    xticks=[1, 3, 5, 7, 9],
    yticks=[-2, 0, 2],
    xlabel="Study source",
    ylabel="CD effect (SD)",
)
key(a, ["Colon", "Ileum"], [BLUE, RED])
note(a, 0.5, 0.93, "q = 0.0012")
a = pan("G", (0, 124, 45, 58), "Ileal epithelium", (10, 10, 4, 13))
s = local("genetic_epithelium").query('cluster=="Epithelial"')
cols = [RED, TEAL, PURPLE]
forest(a, ["A", "B", "TI"], (-7.9, 7.6), [-6, -3, 0, 3, 6], "Log2 fold change")
a.set_ylim(-0.55, 3.13)
a.lines[0].set_ydata([0, 0.81])
for j, n in enumerate(["IBDverse A", "IBDverse B", "TI epithelium"]):
    for k, g in enumerate(["CA2", "RFLNB", "NUPR1"]):
        u = s[(s.cohort == n) & (s.gene == g)].iloc[0]
        ci(a, 2 - j + 0.247 * (1 - k), u, cols[k], field="effect", star=u.q < 0.05)
for k, g in enumerate(["CA2", "RFLNB", "NUPR1"]):
    yy = 3.01 - 0.347 * (k % 2)
    xx = 0.0 if k < 2 else 0.6
    a.plot(xx, yy, marker="o", ms=4.4, c=cols[k], transform=a.get_yaxis_transform(), clip_on=False)
    a.text(xx + 0.055, yy, g, va="center", ha="left", transform=a.get_yaxis_transform())
a = pan("H", (45, 124, 48, 58), "Goblet vs absorptive", (15, 14, 4, 13))
s = local("paired_subtypes")
labs = ["CA2", "RFLNB", "NUPR1", "CCL20", "GSDMB"]
forest(a, labs, (-3.35, 4.31), [-3, 0, 3], "CD contrast")
key(a, ["A", "B"], [BLUE, RED])
for i, g in enumerate(labs):
    for j, (p, c) in enumerate([("0e5c75", BLUE), ("5e9d99", RED)]):
        u = s[(s.panel == p) & (s.gene == g)].iloc[0]
        ci(a, 4 - i + 0.205 * (1 - 2 * j), u, c, star=u.q < 0.05)
a = pan("I", (93, 124, 47, 58), "Gingival CpGs", (15, 12, 3, 13))
m = load("gingiva_methylation")
vi = m.q < 0.05
assert vi.sum() == 2771
x = m.effect_173081
y = m.effect_267170
a.scatter(x, y, s=0.23, color=PAL[15], alpha=0.32, lw=0, rasterized=True)
a.scatter(
    x[vi], y[vi], s=1.2, color=np.where(x[vi] < 0, BLUE, RED), alpha=0.82, lw=0, rasterized=True
)
zero(a)
a.set(
    xlim=(-2.7, 2.25),
    ylim=(-0.65, 0.65),
    xticks=[-2, 0, 2],
    yticks=[-0.5, 0, 0.5],
    xlabel="GSE173081",
    ylabel="GSE267170",
)
note(a, 0.5, 1.084, "2,771 at q < 0.05")
a = pan("J", (140, 124, 43, 58), "CpG and RNA", (15, 12, 3, 13))
d = load("partial_retest").pivot(index=["probe", "gene"], columns="model", values="r").reset_index()
a.plot([-0.82, 0.82], [-0.82, 0.82], lw=0.7, ls="--", color="#40597A")
a.scatter(d.base, d.Plasma, s=17, ec="white", lw=0.3, c=np.where(d.gene.eq("MZB1"), RED, TEAL))
a.set(
    xlim=(-0.85, 0.85),
    ylim=(-0.85, 0.85),
    xticks=[-0.5, 0, 0.5],
    yticks=[-0.5, 0, 0.5],
    xlabel="Base r",
    ylabel="Adjusted r",
)
a.annotate("MZB1", (-0.69, -0.16), xytext=(-0.76, 0.25), arrowprops=dict(arrowstyle="-", lw=0.6))
note(a, 0.5, 1.084, "28 pairs")
a = pan("K", (0, 182, 61, 64), "MZB1 and cg18297349", (12, 17, 29, 13))
v = load("mz_partial")
for i, ax in enumerate([a, plot.sub((37, 199, 20, 34))]):
    t = v[v.model == ["base", "Plasma"][i]]
    for arm, c in [("control", BLUE), ("gingivitis", GOLD), ("case", RED)]:
        z = t[t.arm == arm]
        ax.scatter(z.cpg, z.rna, c=c, s=13, lw=0.27, ec="white")
    x = np.array([t.cpg.min(), t.cpg.max()])
    ax.plot(x, np.polyval(np.polyfit(t.cpg, t.rna, 1), x), lw=0.86, c="black")
    ax.set(
        xlim=(-0.71, 0.69),
        ylim=(-6.6, 6.4),
        xticks=[-0.5, 0, 0.5],
        xticklabels=["−.5", "0", ".5"],
        yticks=[-4, 0, 4],
    )
    if i:
        ax.set_yticklabels([])
    note(ax, 0.5, 1.072, ["Base", "+ plasma"][i])
    note(ax, 0.5, 0.93 if not i else 0.06, ["r = −0.69", "r = −0.16"][i])
a.set_ylabel("RNA residual")
a.set_xlabel("Methylation residual")
a.xaxis.set_label_coords(1.13, -0.186)
key(a, ["HC", "GI", "PD"], [BLUE, GOLD, RED], 1.12, 1.17)
a = pan("L", (61, 182, 38, 64), "Plasma RNA", (10, 14, 4, 13))
u = load("gingiva_mapped")
u["share"] = u.total * u.lineage.eq("Plasma")
y = u.groupby(["arm", "donor"])[["total", "share", "MZB1"]].sum().reset_index()
for arm, c in [("control", BLUE), ("case", RED)]:
    z = y[y.arm == arm]
    a.scatter(100 * z.share / z.total, z.MZB1 * 1000 / z.total, c=c, s=15, ec="white", lw=0.35)
a.set(
    xlim=(-7, 97),
    ylim=(-0.15, 3.19),
    xticks=[0, 45, 90],
    yticks=[0, 1, 2],
    xlabel="PC RNA (%)",
    ylabel="MZB1 per 1,000",
)
key(a, ["HC", "PD"], [BLUE, RED])
note(a, 0.46, 0.94, "ρ = 0.86")
note(a, 0.46, 0.828, "q < 0.001")
a = pan("M", (99, 182, 42, 64), "RNA sources", (16, 14, 3, 13))
t = load("oral_parts_test")
genes = ["MZB1", "JCHAIN", "DERL3", "CD79A", "CXCL8", "IL1B", "SPARCL1", "CLU"]
forest(a, genes, (-538, 982), [-400, 0, 800], "Δ CPM")
key(a, ["Mix", "Within"], [GOLD, PURPLE], 0.34)
for j, g in enumerate(genes):
    for k, (term, c) in enumerate([("Composition", GOLD), ("State", PURPLE)]):
        z = t[(t.gene == g) & (t.term == term)].iloc[0]
        yy = 7 - j + 0.19 * (1 - 2 * k)
        a.barh(yy, z.estimate, color=c, height=0.32)
        if z.q < 0.05:
            a.text(z.estimate + np.sign(z.estimate) * 79, yy - 0.12, "*", va="center", ha="center")
a = pan("N", (141, 182, 42, 64), "Bulk MZB1", (15, 14, 3, 13))
z = (
    load("gingiva_bulk")
    .query("gene=='MZB1'")
    .pivot(index="idx", columns="model", values="effect")
    .loc[["80", "125", "624", "625", "PD_RNA", "PD_RNA_2"]]
)
forest(
    a, ["33774", "351251", "223328+", "223328−", "173078", "223924"], (-0.98, 1.88), [0, 1], "Δ SD"
)
key(a, ["Base", "Adj."], [BLUE, RED], 0.29)
a.hlines(np.arange(6)[::-1], z.base, z.adjusted, color="#233A56", lw=0.9)
for col, c in [("base", BLUE), ("adjusted", RED)]:
    a.scatter(z[col], np.arange(6)[::-1], s=21, lw=0.25, ec="white", c=c, zorder=3)
a.text(1.82, -0.08, "*", ha="center", va="center", weight="bold")
plot.save()
issues, docs, ims = qa_pdf.audit("F6", plot.dir.parent)
(H / "checks.json").write_text(json.dumps(dict(issues=issues, docs=docs), indent=2))
print(issues[:12])
