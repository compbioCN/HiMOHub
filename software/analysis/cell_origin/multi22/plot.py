from himofig import *
from matplotlib.lines import Line2D
from matplotlib.colors import LinearSegmentedColormap
import qa_pdf

D = Path(__file__).resolve().parent


def rd(s):
    return pd.read_table(D / "public" / (s + ".tsv"))


def star(v):
    return "***" if v < 0.001 else "**" if v < 0.01 else "*" if v < 0.05 else ""


def forest(a, h, labels, xlab, colors, xlim, ticks):
    a.axvline(0, color="black", ls=":", lw=0.6)
    for i, r in enumerate(h.itertuples()):
        c = colors[i % len(colors)]
        a.plot([r.lo, r.hi], [i, i], c=c, lw=1.25)
        a.plot(r.beta, i, "o", ms=4.7, mec=c, mfc=c if r.q < 0.05 else "white")
        if r.q < 0.05:
            a.annotate(
                star(r.q), (r.hi, i), xytext=(1.4, -1.4), textcoords="offset points", va="center"
            )
    a.set(
        ylim=(len(labels) - 0.48, -0.5),
        yticks=range(len(labels)),
        yticklabels=labels,
        xlabel=xlab,
        xlim=xlim,
        xticks=ticks,
    )
    a.tick_params(axis="y", length=0)
    a.spines["left"].set_visible(False)


def more(a, d, keys, labels, cs, xt, xlab):
    a.axvline(0, color="black", ls=":", lw=0.65)
    for i, k in enumerate(keys):
        h = d[d.measure == k].reset_index(drop=True)
        assert len(h) == len(labels)
        for j, r in enumerate(h.itertuples()):
            c = cs[i]
            y = j - 0.14 + 0.28 * i
            a.plot([r.lo, r.hi], [y, y], color=c, lw=1.1)
            a.plot(r.beta, y, "o", ms=3.9, mec=c, mfc=c if r.q < 0.05 else "white")
            if r.q < 0.05:
                a.annotate(
                    star(r.q),
                    (r.hi, y),
                    xytext=(1.4, -1.5),
                    textcoords="offset points",
                    va="center",
                )
    a.set(
        xticks=xt,
        yticks=range(len(labels)),
        yticklabels=labels,
        xlabel=xlab,
        ylim=(len(labels) - 0.5, -0.5),
    )
    a.tick_params(axis="y", length=0)
    a.spines["left"].set_visible(False)


def legend(a, colors, nms):
    hs = [
        Line2D([], [], marker="o", lw=0, mec=c, mfc=c, ms=4.5, label=v) for c, v in zip(colors, nms)
    ]
    a.legend(
        handles=hs,
        ncol=2,
        loc="lower center",
        bbox_to_anchor=(0.42, 1.005),
        borderaxespad=0,
        handlelength=0.5,
        columnspacing=0.9,
    )


p = Page("S52", 242)
nm = ["Epithelial", "S100", "IFN", "Cytotoxic", "Barrier"]
genes = ["Stress", "Myeloid", "IFN", "Cytotoxic", "Barrier"]
cs = [RED, GOLD, BLUE, PURPLE, TEAL]
d = rd("Quiet_effects").query('source=="RNA" and model=="Combined" and measure in @genes')
d = d.rename(columns={"measure": "program", "term": "measure"})
a = p.panel("A", (0, 0, 65, 60), "Mucosal RNA", (17, 14, 4, 12))
more(a, d, ["Zero", "Positive"], nm, [TEAL, RED], [-0.8, 0, 0.8], "vs non-IBD (SD)")
a.set_xlim(-0.86, 1.63)
legend(a, [TEAL, RED], ["Zero", "Positive"])
u = pd.read_pickle(D / "private/cross.pkl")[("S100 pair", "All")]
colors = [TEAL, RED]
for i, num in enumerate(["RNA", "Protein"]):
    a = p.panel(
        "BC"[i],
        (65 + 59 * i, 0, 59, 60),
        ["S100A12 and CXCL8", "EN-RAGE and IL-8"][i],
        (13, 10, 4, 12),
    )
    rng = np.random.default_rng(55)
    for j, cond in enumerate([0, 1]):
        v = u[u.Positive == cond][num].to_numpy()
        a.scatter(
            rng.uniform(j - 0.22, j + 0.22, len(v)),
            v,
            s=10,
            color=colors[j],
            alpha=0.6,
            edgecolors="none",
        )
        a.boxplot(
            [v],
            positions=[j],
            widths=0.4,
            showfliers=False,
            patch_artist=True,
            boxprops=dict(facecolor="white", alpha=0.85, lw=0.7),
            medianprops=dict(lw=1.3, color="black"),
            whiskerprops=dict(lw=0.75),
        )
    a.set(
        xticks=[0, 1],
        xticklabels=["Zero", "Positive"],
        ylabel=["Tissue RNA (SD)", "Serum protein (SD)"][i],
        xlim=(-0.57, 1.57),
    )
    r = rd("Quiet_matched").query('program=="S100 pair" and scope=="All" and measure==@num').iloc[0]
    a.set_ylim(a.get_ylim()[0], v.max() + 1.3 if i == 0 else u[num].max() + 1.4)
    a.text(
        0.5,
        0.99,
        "q < 0.001" if i == 0 else "q = %.3f" % r.q,
        ha="center",
        va="top",
        transform=a.transAxes,
    )
g = rd("Quiet_matched")
for j, k in enumerate(["S100 pair", "CXCL pair"]):
    a = p.panel(
        "DE"[j], (j * 61, 60, 61, 60), ["S100A12 and CXCL8", "CXCL9 and CXCL10"][j], (17, 10, 4, 12)
    )
    t = g[g.program.eq(k)]
    h = pd.concat([t[t.scope == "All"], t[(t.measure == "Gap") & t.scope.isin(["CD", "UC"])]])
    forest(
        a,
        h,
        ["RNA", "Serum", "Gap", "CD gap", "UC gap"],
        "Positive vs zero (SD)",
        [RED, BLUE, PURPLE, PURPLE, PURPLE],
        (-0.54, 1.68),
        [-0.5, 0, 0.5, 1, 1.5],
    )
a = p.panel("F", (122, 60, 61, 60), "Serum follow-up", (18, 14, 4, 12))
d = rd("Quiet_longitudinal").rename(columns={"visit_pair": "measure"})
more(
    a,
    d,
    ["Positive to zero", "Positive to positive"],
    ["S100", "CXCL", "Four", "T cell", "MMP"],
    [TEAL, RED],
    [-1, 0, 1],
    "Change (SD)",
)
a.set_xlim(-1.4, 1.05)
legend(a, [TEAL, RED], ["To zero", "Positive"])
rect = rd("Rectal_follow")
ar = rect.query('region=="TSS" and scope=="All"')
a = p.panel("G", (0, 120, 65, 60), "Rectal DNA methylation", (17, 14, 4, 12))
more(
    a, ar, ["Baseline", "Follow-up"], nm, [PAL[3], BLUE], [0, 0.5, 1, 1.5, 2], "TSS vs non-IBD (SD)"
)
a.set_xlim(-0.17, 2.34)
legend(a, [PAL[3], BLUE], ["Baseline", "Follow-up"])
for j, k in enumerate(["TSS", "body_other"]):
    a = p.panel(
        "HI"[j], (65 + 59 * j, 120, 59, 60), ["TSS sites", "Other genic sites"][j], (17, 10, 4, 12)
    )
    h = rect.query("scope=='All' and measure=='Paired change' and region==@k")
    forest(a, h, nm, "Paired change (SD)", cs, (-0.7, 0.27), [-0.6, -0.3, 0])
priv = pd.read_pickle(D / "private/methscores.pkl")
a = p.panel("J", (0, 180, 65, 62), "Stress minus cytotoxicity", (13, 10, 5, 12))
ds = []
for k, (obs, co, pre, post, ref) in priv.items():
    dx = obs.loc[post.index].to_numpy() - obs.loc[pre.index].to_numpy()
    ds.append(dx[:, 0] - dx[:, 3])
a.axhline(0, ls=":", color="black", lw=0.7)
for i, y in enumerate(np.array(ds).T):
    a.plot([0, 1], y, c="#b6c9d9", lw=0.5, zorder=0, alpha=0.78)
for j, dj in enumerate(ds):
    a.scatter([j] * len(dj), dj, s=9, color=[RED, BLUE][j], lw=0, zorder=2)
a.plot([0, 1], np.mean(ds, axis=1), "D-", ms=5, color="black")
a.set(
    xlim=(-0.44, 1.44), xticks=[0, 1], xticklabels=["TSS", "Other"], ylabel="Change contrast (SD)"
)
a.set_ylim(a.get_ylim()[0], a.get_ylim()[1] + 0.6)
a.text(0.5, 0.985, "q < 0.001", transform=a.transAxes, ha="center", va="top")
r = rd("Rectal_interaction")
for j, scope in enumerate(["All", "Week 52"]):
    a = p.panel(
        "KL"[j],
        (65 + 59 * j, 180, 59, 62),
        ["All pairs (n = 73)", "Week 52 (n = 35)"][j],
        (17, 14, 3.5, 12),
    )
    h = r[r.scope.eq(scope) & r.program.str.startswith("Stress vs")].rename(
        columns={"genes": "measure"}
    )
    more(
        a,
        h,
        ["Full", "Shared genes"],
        nm[1:],
        [PURPLE, TEAL],
        [0, 0.4, 0.8],
        "TSS minus other (SD)",
    )
    a.set_xlim(-0.15, 1.05)
    legend(a, [PURPLE, TEAL], ["All", "Shared"])
p.save()
print(qa_pdf.audit("S52", HERE / "output")[0][:10])
