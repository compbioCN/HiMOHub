from himofig import *
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.ticker import MaxNLocator
from matplotlib.lines import Line2D
from measure import tag, scope, dx, names, skin, P, Q
import qa_pdf


def read(n):
    return pd.read_table(P / ("Recovery_" + n + ".tsv"))


def ordered(d, k, c="program"):
    return d.set_index(c).loc[k].reset_index()


def stars(r):
    return "***" if r.q < 0.001 else "**" if r.q < 0.01 else "*" if r.q < 0.05 else ""


cc = {
    "Stress": RED,
    "Myeloid": GOLD,
    "IFN": BLUE,
    "Cytotoxic": PURPLE,
    "Tcell": PURPLE,
    "Effector": PAL[7],
    "MNP": GOLD,
    "OAS": BLUE,
}
tissue = {"Skin": TEAL, "Gut": BLUE, "Joint": PURPLE, "Nose": GOLD, "Fat": PAL[3]}
style = {
    "Stress": "Stress",
    "Myeloid": "S100",
    "IFN": "IFN",
    "Cytotoxic": "Cytotoxic",
    "Tcell": "T cell",
    "Effector": "Effector",
    "MNP": "MNP",
    "OAS": "OAS",
}


def axis(a, names, xlab):
    a.set(
        yticks=np.arange(len(names)), yticklabels=names, ylim=(len(names) - 0.5, -0.5), xlabel=xlab
    )
    a.tick_params(axis="y", length=0)
    a.spines["left"].set_visible(False)


def forest(a, d, xlab="Change (SD)", labs=None, cs=None, ticks=3):
    a.axvline(0, lw=0.72, color="k", ls=":")
    for i, r in enumerate(d.itertuples()):
        c = cs[i] if cs else cc.get(r.program, TEAL)
        a.plot([r.lo, r.hi], [i, i], lw=1.1, color=c)
        a.scatter(
            r.beta, i, s=22, lw=1, edgecolor=c, facecolor=c if r.q < 0.05 else "white", zorder=4
        )
        if stars(r):
            a.annotate(
                stars(r),
                (r.hi, i),
                xytext=(1.4, -1.5),
                textcoords="offset points",
                va="center",
                size=9,
            )
    axis(a, labs if labs else [style[j] for j in d.program], xlab)
    x, y = a.get_xlim()
    a.set_xlim(x, y + (y - x) * 0.14)
    a.xaxis.set_major_locator(MaxNLocator(ticks))


st = [
    "117239",
    "201827",
    "268958",
    "69967",
    "193128",
    "130588",
    "140684",
    "112366",
    "92415",
    "139179",
    "24742",
    "45867",
    "97165",
    "172188",
    "198520",
    "118243",
]
ids = ["GSE" + k for k in st]
full = read("paired")
av = read("summary")
adj = read("adjusted")
epi = read("epithelium")
p = Page("S50", 247)
a = p.panel("A", (0, 0, 67, 85), "Paired changes across tissues", (25.3, 8, 3, 18))
m = full.pivot(index="study", columns="program", values="beta").loc[ids, names]
q = full.pivot(index="study", columns="program", values="q").loc[ids, names]
cm = LinearSegmentedColormap.from_list("RNA", [BLUE, "#9ad6de", "white", "#facb92", RED])
# Equal signed limits for all cohorts.
im = a.imshow(m.values, cmap=cm, vmin=-1.5, vmax=1.5, aspect="auto", interpolation="nearest")
a.set_yticks(range(len(st)), [dx(k) + " " + k for k in st])
a.set_xticks(
    range(len(names)), [style[i] for i in names], rotation=60, ha="right", rotation_mode="anchor"
)
a.tick_params(length=0)
a.spines[:].set_visible(False)
i, j = np.where(q.values < 0.05)
a.scatter(j, i, s=8, c="k")
for n, k in enumerate(st):
    a.add_patch(mpl.patches.Rectangle((-0.99, n - 0.5), 0.33, 1, color=tissue[scope(k)], lw=0))
for y in [6.5, 9.5, 14.5]:
    a.axhline(y, color="white", lw=1)
a.set_xlim(-1, 6.5)
bar = p.fig.colorbar(
    im, cax=p.sub((4, 72, 15, 2.5)), ticks=[-1.5, 0, 1.5], orientation="horizontal"
)
bar.ax.tick_params(length=1, pad=1)
bar.outline.set_linewidth(0.5)
a = p.panel("B", (67, 0, 60, 85), "Cytotoxic minus stress", (16, 9, 3, 12))
g = ordered(full[full.program == "Cytotoxic minus Stress"], ids[:10], "study")
r = epi.query('group_set=="Gut and skin" and scale=="Full" and program=="Cytotoxic minus Stress"')
forest(
    a,
    pd.concat([g, r]),
    "Change contrast (SD)",
    st[:10] + ["Mean"],
    [TEAL] * 7 + [BLUE] * 3 + ["black"],
)
a.set_xticks([-1, 0, 1, 2])
cc.update(Stromal=TEAL, MMP=RED)
a = p.panel("C", (127, 0, 56, 85), "Synovial matrix RNA", (15, 15, 3, 12))
a.axvline(0, lw=0.7, color="k", ls=":")
for j, lab in enumerate(["Stromal", "MMP"]):
    v = ordered(full[full.program == lab], ids[10:15], "study")
    r = av.query('tissue=="Joint" and program==@lab')
    for i, r0 in enumerate(pd.concat([v, r]).itertuples()):
        c = cc[lab]
        y = i + (j - 0.5) * 0.31
        a.hlines(y, r0.lo, r0.hi, lw=1, color=c)
        a.scatter(r0.beta, y, s=15, color=c if r0.q < 0.05 else "white", ec=c, lw=1, zorder=3)
axis(a, st[10:15] + ["Mean"], "Change (SD)")
a.set_xticks([-1, 0, 1, 2])
a.legend(
    [Line2D([], [], marker="o", color=cc[i], ms=4, lw=0) for i in ["Stromal", "MMP"]],
    ["Stromal", "MMP"],
    loc="lower center",
    bbox_to_anchor=(0.32, 1.012),
    ncol=2,
    columnspacing=0.55,
    handlelength=0.75,
    borderpad=0,
)
a = p.panel("D", (0, 86, 62, 53), "Relative to epithelial stress", (18, 10, 4, 12))
d = epi.query(
    'group_set=="Gut and skin" and scale=="Full" and program.str.contains("minus")', engine="python"
)
z = [j.split(" minus ")[0] for j in d.program]
forest(a, d, "Change contrast (SD)", [style[j] for j in z], [cc[j] for j in z])
a.set_xticks([0, 0.5, 1])
studies = ["GSE" + i for i in ["201827", "69967", "130588", "140684", "112366", "92415"]]
for j, suffix in enumerate(["Stress", "IFN"]):
    a = p.panel(
        "EF"[j],
        (62 + j * 60, 86, 60, 53),
        ["Cytotoxic minus stress", "Cytotoxic minus IFN"][j],
        (18, 9, 4, 12),
    )
    v = ordered(adj[adj.program == "Cytotoxic minus " + suffix], studies, "study")
    u = read("adjusted_pool")
    r = u[u.program == "Cytotoxic minus " + suffix]
    forest(
        a,
        pd.concat([v, r]),
        "Drug minus placebo",
        [i[3:] for i in studies] + ["Mean"],
        [TEAL] * 4 + [BLUE] * 2 + ["black"],
    )
    a.set_xticks([-1, 0, 1, 2])
programs = ["Stress", "Myeloid", "IFN", "Cytotoxic", "Tcell", "Effector"]
for j, k in enumerate(["112366", "201827", ""]):
    a = p.panel(
        "GHI"[j],
        (61 * j, 139, 61, 52),
        ["Ustekinumab, ileum", "Secukinumab, skin", "Between trials"][j],
        (18, 9, 4, 12),
    )
    h = (
        read("trial_pairs").query('first=="GSE112366" and second=="GSE201827"')
        if not k
        else adj[adj.study == "GSE" + k]
    )
    forest(a, ordered(h, programs), "Drug minus placebo" if k else "Ileum minus skin")
    a.set_xticks([-1, 0, 1] if j == 0 else [-1.5, -1, -0.5, 0] if j == 1 else [0, 1, 2])
a = p.panel("J", (0, 191, 62, 55), "Skin minus adipose tissue", (18, 9, 4, 12))
h = read("fat").query('arm=="Active" and tissue=="Skin minus fat"')
forest(a, ordered(h, names), "Change contrast (SD)")
a.set_xticks([-1.2, -0.6, 0, 0.6])
v = read("long")
for j, k in enumerate(["112366", "201827"]):
    a = p.panel(
        "KL"[j], (62 + 60 * j, 191, 60, 55), ["Crohn disease", "Psoriasis"][j], (13, 16, 5, 12)
    )
    a.axhline(0, color="k", ls=":", lw=0.7)
    for i, g in enumerate(["IFN", "Cytotoxic"]):
        y = v[(v.study == "GSE" + k) & (v.program == g) & (v.measure == "Change")]
        a.errorbar(
            [0] + y.visit.to_list(),
            [0] + y.beta.to_list(),
            yerr=[0] + (y.hi - y.beta).to_list(),
            lw=1.25,
            marker="oD"[i],
            color=cc[g],
            ms=4,
            elinewidth=0.75,
            capsize=1.6,
            label=style[g],
        )
    a.set(
        xticks=[0] + y.visit.to_list(),
        xlabel="Week",
        ylabel="Change (SD)",
        xlim=(-3, y.visit.max() + 4),
        ylim=(-1.87, 0.66),
        yticks=[-1.5, -1, -0.5, 0, 0.5],
    )
    a.legend(
        loc="lower center",
        bbox_to_anchor=(0.41, 1.01),
        ncol=2,
        handlelength=1.1,
        columnspacing=0.8,
        borderpad=0,
    )
p.save()
flags, _, _ = qa_pdf.audit("S50", p.dir.parent)
print(flags[:20])
