from himofig import *
import qa_pdf
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D

D = Path(__file__).resolve().parent


def read(name):
    return pd.read_table(D / f"public/Course_{name}.tsv")


p = Page("S48", 246)
ct = read("contrasts").query("arm=='Treated'")
av = read("average")
drug = read("arms")
profile = read("profiles").query("arm=='Treated'")
lg = read("long")
rsp = read("responders")
studies = ["117239", "201827", "268958", "69967", "193128", "130588", "140684"]


def st_sort(a):
    return a.assign(y=a.study.str[3:].map(studies.index)).sort_values("y")


def order(a, h):
    return a.set_index("program").loc[h].reset_index()


cc = {
    "Stress": RED,
    "Myeloid": GOLD,
    "IFN": BLUE,
    "Cytotoxic": PURPLE,
    "Cornified": TEAL,
    "Keratin": PAL[3],
    "Tcell": PURPLE,
    "Effector": PAL[7],
    "MNP": GOLD,
    "OAS": BLUE,
    "Differentiation": TEAL,
}
labels = ["Stress", "Myeloid", "IFN", "Cytotoxic", "Cornified"]
ab = {
    "Stress": "Epithelial",
    "Myeloid": "S100",
    "IFN": "IFN",
    "Cytotoxic": "Cytotoxic",
    "Cornified": "Cornified",
    "Tcell": "T cell",
    "Effector": "Effector",
    "Keratin": "Keratin",
    "Differentiation": "Diff.",
}
orders = [ab[j] for j in labels]


def star(r):
    return "***" if r.q < 0.001 else "**" if r.q < 0.01 else "*" if r.q < 0.05 else ""


def forest(a, d, names, title, cs=None, stars=True):
    a.axvline(0, lw=0.7, ls=":", color="#455865")
    for j, r in enumerate(d.itertuples()):
        col = cs[j] if cs is not None else cc.get(r.program, BLUE)
        a.plot([r.lo, r.hi], [j, j], color=col, lw=1.3)
        a.scatter(
            r.beta, j, s=23, c=col if r.q < 0.05 else "white", edgecolor=col, lw=0.95, zorder=4
        )
        if stars:
            a.annotate(
                star(r),
                (r.hi, j),
                xytext=(2, -1.1),
                textcoords="offset points",
                va="center",
                ha="left",
                fontsize=9,
            )
    a.set(yticks=np.arange(len(d)), yticklabels=names, ylim=(len(d) - 0.5, -0.5), xlabel=title)
    a.spines["left"].set_visible(False)
    a.tick_params(axis="y", length=0)


a = p.panel("A", (0, 0, 64, 64), "Skin at weeks 12 and 16", (20, 9, 9, 19))
df = ct[ct.outcome.eq("Change")]
mat = df.pivot(index="study", columns="program", values="beta").loc[
    ["GSE" + x for x in studies], labels
]
qs = df.pivot(index="study", columns="program", values="q").loc[mat.index, labels]
cmap = LinearSegmentedColormap.from_list(
    "dual", ["#497fb3", "#9fcbe2", "#fafdfe", "#f5c396", "#db5942"]
)
im = a.imshow(mat, aspect="auto", vmin=-2, vmax=2, cmap=cmap)
for i in range(len(mat)):
    for j in range(5):
        if qs.iloc[i, j] < 0.05:
            a.plot(j, i, "o", c="black", ms=2.7)
a.axhline(4.5, lw=1, color="white")
a.set(xticks=np.arange(5), yticks=np.arange(7), yticklabels=mat.index)
a.set_xticklabels(orders, rotation=52, ha="right", rotation_mode="anchor")
a.tick_params(length=0, pad=2)
for s in a.spines.values():
    s.set_visible(False)
c = p.sub((59.8, 13, 2.3, 26))
p.fig.colorbar(im, cax=c, ticks=[-2, 0, 2])
c.yaxis.set_ticks_position("left")
c.tick_params(length=0, pad=1)
c.set_title("SD", fontsize=9, fontweight="normal")
a = p.panel("B", (64, 0, 57, 64), "Seven studies", (16.5, 8, 4.5, 13))
z = labels + ["Keratin", "Tcell", "Effector"]
d = order(av[av.outcome == "Change"], z)
forest(a, d, [ab[x] for x in z], "Change (SD)")
a.set(xticks=[-1.5, -0.75, 0, 0.75], xlim=(-1.9, 1.05))
a = p.panel("C", (121, 0, 62, 64), "Cytotoxic minus stress", (20, 8, 4.5, 13))
d = st_sort(df[df.program == "Cytotoxic vs Stress"])
summary = av.query("outcome=='Change' and program=='Cytotoxic vs Stress'")
d = pd.concat([d, summary])
forest(
    a,
    d,
    ["GSE" + x for x in studies] + ["Mean"],
    "Change difference (SD)",
    [PURPLE] * 5 + [TEAL] * 2 + ["black"],
)
a.set(xticks=[-1, 0, 1, 2], xlim=(-1.15, 2.47))
a.axhline(6.5, lw=0.6, color="#94a3af")
# common legend
for j, k in enumerate(["268958", "130588", "69967"]):
    studies1 = ["Brodalumab", "Dupilumab", "Tofacitinib"]
    a = p.panel("DEF"[j], (j * 61, 64, 61, 59), studies1[j], (13.5, 14.5, 5, 12.2))
    d = profile[profile.study.eq("GSE" + k)]
    a.axhline(0, lw=0.6, color="#405061", ls=":")
    for label, shape in zip(labels, "o^DsP"):
        b = d[d.program.eq(label)].sort_values("week")
        a.plot(
            b.week,
            b.beta,
            marker=shape,
            c=cc[label],
            lw=1.3,
            ms=4,
            markeredgewidth=0.3,
            markeredgecolor="white",
        )
    a.set(
        ylim=(-1, 2.1),
        yticks=[-1, 0, 1, 2],
        xlabel="Week",
        ylabel="Gap (SD)",
        xticks=([0, 2, 4, 12] if k == "69967" else b.week.values),
    )
    jj = [[0, 1], [2, 3], [4]][j]
    a.legend(
        [Line2D([], [], color=cc[labels[i]], marker="o^DsP"[i], ms=4, lw=1.1) for i in jj],
        [orders[i] for i in jj],
        loc="center left",
        bbox_to_anchor=(-0.14, 1.165),
        ncol=len(jj),
        columnspacing=1.5,
        handlelength=1.4,
    )
    a.text(0.98, 0.95, "n = " + str(d.n.max()), transform=a.transAxes, va="top", ha="right")
a = p.panel("G", (0, 123, 61, 61), "Drug minus placebo", (20, 8, 4.2, 13))
d = st_sort(drug[(drug.program == "Cytotoxic vs Stress") & (drug.outcome == "Change")])
m = read("interaction").query("outcome=='Change' and program=='Cytotoxic vs Stress'")
forest(
    a, pd.concat([d, m]), list(d.study) + ["Mean"], "Change contrast (SD)", [BLUE] * 4 + ["black"]
)
a.set(xticks=[-1, 0, 1, 2, 3], xlim=(-1.65, 3.15))
a = p.panel("H", (61, 123, 61, 61), "Nonlesional skin", (17, 13, 4, 13))
d = ct[ct.outcome.eq("Reference change")]
a.axvline(0, ls=":", lw=0.7, color="#455865")
for j, k in enumerate(["201827", "130588", "140684"]):
    v = order(d[d.study.eq("GSE" + k)], labels)
    c0 = [PURPLE, TEAL, BLUE][j]
    for i, r in enumerate(v.itertuples()):
        y = i + (j - 1) * 0.23
        a.hlines(y, r.lo, r.hi, color=c0, lw=1)
        a.scatter(
            r.beta,
            y,
            s=15,
            edgecolor=c0,
            c=c0 if r.q < 0.05 else "white",
            zorder=4,
            lw=0.9,
            label=["Sec", "Dup", "Ust"][j] if i == 0 else None,
        )
a.legend(
    [Line2D([], [], c=c, marker="o", lw=0) for c in [PURPLE, TEAL, BLUE]],
    ["Sec", "Dup", "Ust"],
    loc="lower center",
    bbox_to_anchor=(0.38, 1.0),
    ncol=3,
    columnspacing=0.72,
    handlelength=0.7,
    borderpad=0,
)
a.set(
    yticks=range(5),
    yticklabels=orders,
    ylim=(4.65, -0.65),
    xlabel="Change (SD)",
    xticks=[-2, -1, 0, 1],
)
a.spines["left"].set_visible(False)
a.tick_params(axis="y", length=0)
a = p.panel("I", (122, 123, 61, 61), "Secukinumab (n = 27)", (13, 9, 6, 13))
a.axhline(0, lw=0.65, color="#455865", ls=":")
for j, (h, shape) in enumerate(zip(labels, "o^DsP")):
    v = lg[lg.program.eq(h) & lg.week.ne("52 vs 12")]
    a.plot(
        v.week.astype(int),
        v.beta,
        color=cc[h],
        marker=shape,
        lw=1.3,
        ms=4,
        markeredgewidth=0.3,
        markeredgecolor="white",
    )
a.set(
    xticks=[0, 12, 52],
    yticks=[-0.5, 0, 0.5, 1, 1.5],
    ylim=(-0.6, 1.65),
    xlabel="Week",
    ylabel="Paired gap (SD)",
)
a.annotate(
    "q = 0.046",
    (52, 0.513),
    xytext=(24, 1.18),
    fontsize=9,
    arrowprops=dict(arrowstyle="-", color=BLUE, lw=0.7),
)
for j, k in enumerate(["117239", "130588"]):
    a = p.panel(
        "JK"[j], (61 * j, 184, 61, 62), ["PASI75 (n = 50)", "EASI75 (n = 11)"][j], (17.3, 8, 4, 13)
    )
    z = labels + ["Tcell", "Effector", "Keratin"]
    d = order(rsp[(rsp.study.eq("GSE" + k)) & (rsp.stage == "Change")], z)
    forest(a, d, [ab[x] for x in z], "Change (SD)")
    a.set(xticks=[-2, -1, 0, 1], xlim=(-2.6, 1.68))
a = p.panel("L", (122, 184, 61, 62), "Relative persistence", (22, 9, 4, 13))
d = read("scaled").rename(columns={"contrast": "program"})
forest(
    a,
    d,
    ["Cyt. − Epi.", "Eff. − KRT", "IFN − Epi.", "T − KRT"],
    "Fraction difference",
    [PURPLE, BLUE, BLUE, PURPLE],
)
a.set(xticks=[0, 0.5, 1], xlim=(-0.12, 1.25))
p.save()
issues, _, _ = qa_pdf.audit("S48", p.dir.parent)
print(len(issues), issues[:15])
