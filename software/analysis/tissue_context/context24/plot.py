from himofig import *
from evidence import read
import qa_pdf
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.ticker import MaxNLocator

p = Page("S62", 241)
e = read("effects")
sp = read("space")
h = read("methyl")
names = ["CCR6 T", "C1Q Mac", "WNT2B Fib", "IgG plasma"]
colors = [RED, BLUE, TEAL, PURPLE]


def heat(a, df, cols, rows, xx, yy, w, scale=1):
    im = a.imshow(
        df.pivot(index="label", columns="type", values="beta").reindex(index=rows, columns=cols),
        cmap=LinearSegmentedColormap.from_list("bi", [BLUE, "white", RED]),
        aspect="auto",
        vmin=-scale,
        vmax=scale,
    )
    for i, j in zip(*np.where(np.isnan(im.get_array().data))):
        a.add_patch(
            plt.Rectangle(
                (j - 0.5, i - 0.5), 1, 1, facecolor="white", edgecolor="#b0b6bd", lw=0, hatch="///"
            )
        )
    a.set_xticks(range(len(cols)), cols, rotation=43, ha="left", rotation_mode="anchor")
    a.xaxis.tick_top()
    a.set_yticks(range(len(rows)), rows)
    a.tick_params(length=0)
    a.spines[:].set_visible(False)
    i, j = np.where(
        df.pivot(index="label", columns="type", values="q").reindex(index=rows, columns=cols) < 0.05
    )
    a.scatter(j, i, s=8, lw=0, c="k")
    p.fig.colorbar(
        im, cax=p.sub((xx, yy, w, 2.4)), orientation="horizontal", ticks=[-scale, 0, scale]
    )


def forest(a, z, labels, xlab, color=None):
    a.axvline(0, lw=0.65, ls=":", c="k")
    for j, row in enumerate(z.itertuples()):
        c = color[j] if color else BLUE
        a.plot([row.lo, row.hi], [j, j], c=c)
        a.plot(row.beta, j, "o", ms=4.5, mfc=c if row.q < 0.05 else "white", mec=c)
    a.set(ylim=(len(z) - 0.4, -0.55), yticks=np.arange(len(z)), yticklabels=labels, xlabel=xlab)
    a.spines["left"].set_visible(False)
    a.tick_params(axis="y", length=0)
    a.xaxis.set_major_locator(MaxNLocator(4, min_n_ticks=3))


a = p.panel("A", (0, 0, 64, 95), "Paired target scores", (17, 25, 9, 13))
t = e[(e.kind == "TF") & (e.contrast == "Paired IN")].rename(
    columns={"signal": "label", "subtype": "type"}
)
factors = [
    "IRF1",
    "STAT1",
    "STAT2",
    "RUNX1",
    "NFATC2",
    "REL",
    "NFKB2",
    "KLF4",
    "SOX9",
    "GLI2",
    "ATF2",
    "ELK1",
    "SRF",
]
heat(a, t, names, factors, 20, 84, 29, 1.1)
a = p.panel("B", (64, 0, 63, 48), "CCR6+ T cells", (18, 9, 5, 12))
f = read("depth")
f = f[f.subtype.eq("CCR6 T")].set_index("signal").loc[factors[:7]]
forest(a, f, f.index, "Matched change (SD)", [RED] * 7)
a = p.panel("D", (64, 48, 63, 47), "Fibroblasts and plasma", (18, 9, 5, 12))
f = (
    read("depth")
    .set_index(["subtype", "signal"])
    .loc[[("WNT2B Fib" if k in factors[7:9] else "IgG plasma", k) for k in factors[7:]]]
)
forest(a, f, f.index.get_level_values(1), "Matched change (SD)", [TEAL] * 2 + [PURPLE] * 4)
a.axhline(1.5, c="k", lw=0.5)
s = ["TNFRSF4", "ORMDL3", "ETS1", "CCL20", "IRGM"]
for j, (k, name) in enumerate(
    [("Paired IN", "Risk-linked genes"), ("Follow IN vs II", "Follow-up RNA")]
):
    a = p.panel("CE"[j], (127, j * 48, 56, 47), name, (19, 9, 4, 12))
    f = (
        e[(e.contrast == k) & (e.subtype == "CCR6 T") & (e.kind == "Cis")]
        .set_index("signal")
        .loc[s]
    )
    forest(a, f, s, ["Change (log2)", "I–N vs I–I (log2)"][j], [RED] * 5)
a = p.panel("F", (0, 95, 62, 72), "Colocalization", (20, 8, 5, 13))
u = read("risk").query("subtype=='CCR6 T'").set_index("gene").loc[s]
a.set(
    ylim=(4.6, -0.6),
    yticks=range(5),
    yticklabels=s,
    xlim=(0.78, 1.02),
    xticks=[0.8, 0.9, 1],
    xlabel="H4 probability",
)
for i, r in enumerate(u.itertuples()):
    a.plot([0.8, r.H4], [i, i], color=BLUE)
    a.plot(r.H4, i, "o", ms=5, c=BLUE)
    a.text(0.8, i - 0.25, r.trait)
for j, (k, name) in enumerate([("TSS", "Start site CpGs"), ("body_other", "Other genic CpGs")]):
    a = p.panel("GH"[j], (62 + 60 * j, 95, 60, 72), name, (20, 14, 4, 13))
    f = h.query("kind=='Cis' and scope=='All' and region==@k")
    a.axvline(0, c="k", lw=0.75, ls=":")
    for idx, (contrast, dy, c) in enumerate([("Baseline", -0.16, BLUE), ("Follow", 0.16, RED)]):
        z = f[f.contrast == contrast].set_index("signal").reindex(s)
        for i, row in enumerate(z.itertuples()):
            a.plot([row.lo, row.hi], [i + dy] * 2, c=c)
            a.plot(
                row.beta,
                i + dy,
                "o",
                ms=4,
                mec=c,
                mfc=c if row.q < 0.05 else "white",
                label=["Base", "Follow-up"][idx] if i == 0 else "",
            )
    a.set(
        ylim=(4.6, -0.6),
        yticks=range(5),
        yticklabels=s,
        xlabel="UC vs control (SD)",
        xlim=(-0.55, 2.30),
        xticks=[0, 1, 2],
    )
    a.legend(
        loc="lower right", bbox_to_anchor=(1.05, 1.0), ncol=2, columnspacing=0.6, handlelength=0.75
    )
a = p.panel("I", (0, 167, 59, 74), "Colon neighborhoods", (22, 24, 8, 13))
z = sp.query("ring=='gap' and organ=='Colon'").rename(
    columns={"partner": "label", "signal": "type"}
)
heat(
    a,
    z,
    ["CCL20", "CXCL9/10", "IFNG"],
    ["IgG plasma", "C1Q Mac", "Residency T", "Inflam. Fib"],
    22,
    230,
    26,
    0.5,
)
a = p.panel("J", (59, 167, 61, 74), "CXCL9/10 neighbors", (14, 11, 5, 11))
v = pd.read_pickle(HERE / "context24/private/space.pkl").query(
    "organ=='Colon' and partner=='IgG plasma' and signal=='CXCL9/10'"
)
a.axhline(0, ls=":", lw=0.75, c="k")
for row in v.itertuples():
    a.plot([0, 1], [row.outer, row.near], "-o", color=TEAL if row.dx == "UC" else BLUE)
a.set(xlim=(-0.25, 1.25), xticks=[0, 1], xticklabels=["Outer", "Inner"], ylabel="IgG vs IgA (pp)")
a.text(0.54, 1.02, "q = 0.006", transform=a.transAxes, ha="center")
a = p.panel("K", (120, 167, 63, 74), "Local composition", (20, 9, 5, 13))
z = (
    read("rings")
    .query("signal=='CXCL9/10'")
    .set_index("model")
    .loc[["Main", "Local plasma and epithelium", "Cell fractions"]]
)
forest(a, z, ["Base", "PC + Epi", "Five\ngroups"], "Ring gap (pp)", [PURPLE] * 3)
p.rects = dict(sorted(p.rects.items()))
p.titles = dict(sorted(p.titles.items()))
p.save()
print(qa_pdf.audit("S62", p.dir.parent)[0][:12])
