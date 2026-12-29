"""S63. Distinguish contemporaneous and later endoscopic recurrence."""

from himofig import *
import qa_pdf
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.ticker import MaxNLocator

D = HERE / "clinical24"
Q = D / "private"
O = D / "public"


def tab(s):
    return pd.read_table(O / f"Clinical24_{s}.tsv")


def heat(a, m, v, where, lim, xs, label, horizontal=False):
    cmap = LinearSegmentedColormap.from_list("rwb", [BLUE, "#97C3E2", "white", "#F6A99B", RED])
    im = a.imshow(m, aspect="auto", interpolation="nearest", vmin=-lim, vmax=lim, cmap=cmap)
    a.set_xticks(range(len(xs)), xs)
    a.xaxis.tick_top()
    a.set_yticks(range(len(m)), m.index)
    a.spines[:].set_visible(False)
    a.tick_params(length=0, pad=2)
    j, i = np.where(v < 0.05)
    a.scatter(i, j, c="black", s=8, linewidths=0)
    for k in [3.5, 7.5, 11.5]:
        a.axhline(k, c="white", lw=1)
    b = p.sub(where)
    bar = p.fig.colorbar(im, cax=b, orientation="horizontal", ticks=[-lim, 0, lim])
    bar.outline.set_visible(False)
    b.tick_params(length=2, pad=1)
    b.text(-0.13, 0.6, label, transform=b.transAxes, ha="right", va="center")


def forest(a, m, c, ticks, xlim, xlabel):
    a.axvline(0, ls=":", c="k", lw=0.65)
    for j, v in enumerate(m.itertuples()):
        a.plot([v.lo, v.hi], [j, j], c=c, lw=1)
        a.plot(v.beta, j, marker="o", mec=c, mfc=c if v.q < 0.05 else "white", ms=4.2)
        if v.q < 0.05:
            a.annotate(
                "***" if v.q < 0.001 else "**" if v.q < 0.01 else "*",
                (v.hi, j),
                xytext=(1.4, -1.6),
                textcoords="offset points",
                va="center",
            )
    a.set(
        yticks=range(len(m)),
        yticklabels=m.index,
        ylim=(len(m) - 0.45, -0.62),
        xticks=ticks,
        xlim=xlim,
        xlabel=xlabel,
    )
    a.spines.left.set_visible(False)
    a.tick_params(axis="y", length=0)
    if len(m) > 12:
        for k in [3.5, 7.5, 11.5]:
            a.axhline(k, c="#D6D8DF", lw=0.5, zorder=-3)


def qtext(q):
    return "q < 0.001" if q < 0.001 else f"q = {q:.3f}"


p = Page("S63", 240)
df = pd.read_pickle(Q / "paired.pkl")
b = df.xs("M0I", level=1)
m = df.xs("M6", level=1)
ii = b.index.intersection(m.index)
bi = b.loc[ii]
mi = m.loc[ii]
u = tab("changes")
z = tab("grades")
med = "Mediators"
s = "Endoscopy vs inflamed"
for i, flag in enumerate([False, True]):
    k = "Recurrence" if flag else "i0"
    c = RED if flag else TEAL
    q = u[(u.tissue == s) & (u.marker == med) & (u.condition == k)].iloc[0]
    a = p.panel("AB"[i], (i * 57, 0, 57, 60), f"{k}, n = {q.people}", (13, 9, 4, 8))
    d = pd.concat([bi[med], mi[med]], axis=1)[bi["any"] == flag]
    a.axhline(0, c="k", lw=0.65, ls=":")
    for row in d.values:
        a.plot([0, 1], row, "-o", c=c, lw=0.64, ms=2.45, alpha=0.39)
    a.plot([0, 1], d.mean(), "-D", c="k", lw=1.4, ms=4.4)
    a.set(
        xlim=(-0.24, 1.24),
        xticks=[0, 1],
        xticklabels=["Resection", "Month 6"],
        ylim=(-2, 6.65),
        yticks=[-2, 0, 2, 4, 6],
        ylabel="Mediator RNA (SD)",
    )
    a.text(0.5, 0.99, qtext(q.q), transform=a.transAxes, ha="center", va="top")
a = p.panel("C", (114, 0, 69, 60), "Month 6 endoscopy", (16, 9, 4, 13))
a.axhline(0, c="k", lw=0.65, ls=":")
for j, v in enumerate(z[(z.marker == med) & (z.tissue == "Month 6")].itertuples()):
    c = TEAL if j == 0 else RED
    a.plot([j, j], [v.lo, v.hi], c=c, lw=1.2)
    a.plot(j, v.beta, "o", c=c, ms=4.6)
a.set(
    xticks=range(6),
    xticklabels=["i0", "i1", "i2a", "i2b", "i3", "i4"],
    xlim=(-0.5, 5.5),
    ylim=(-0.84, 1),
    yticks=[-0.5, 0, 0.5, 1],
    ylabel="Mediator RNA (SD)",
    xlabel="Rutgeerts grade",
)
order = [
    "Residency",
    "Type 17",
    "Effector",
    "Interferon",
    "C1Q",
    "CXCL9/10",
    "Myeloid stress",
    "Secretory",
    "Mediators",
    "Niche",
    "Matrix",
    "Injury",
    "T cell gap",
    "Myeloid gap",
    "Niche gap",
    "Matrix gap",
]
m0 = u[u.tissue.eq(s)]
a = p.panel("D", (0, 60, 51, 96), "Paired changes", (24, 14, 4, 13))
arr = lambda v: m0.pivot(index="marker", columns="condition", values=v).loc[
    order, ["i0", "Recurrence"]
]
heat(a, arr("beta"), arr("q"), (20, 145, 22, 2.2), 1.5, ["i0", "Rec."], "SD")
a = p.panel("E", (51, 60, 66, 96), "Difference in change", (25, 11, 4, 13))
f = tab("shift")
f = f[(f.tissue == s) & (f.model == "Adjusted")]
forest(
    a,
    f[f.endpoint == "any"].set_index("marker").loc[order],
    PURPLE,
    [-1, 0, 1],
    (-1.5, 1.88),
    "Difference (SD)",
)
a = p.panel("F", (117, 60, 66, 96), "Adjusted month 6 RNA", (25, 11, 5, 13))
w = tab("baseline")
forest(
    a,
    w[w.endpoint == "any"].set_index("marker").loc[order],
    BLUE,
    [-0.5, 0, 0.5, 1],
    (-0.68, 1.17),
    "Difference (SD)",
)
for i, (t, col, name) in enumerate(
    [
        ("Inflamed", BLUE, "Inflamed tissue"),
        ("Month 6", RED, "Month 6"),
        (s, PURPLE, "Paired change"),
    ]
):
    a = p.panel("GHI"[i], (61 * i, 156, 61, 43), name, (16, 9, 4, 12))
    d = tab("genes")
    d = d[(d.tissue == t) & (d.endpoint == "any")].set_index("marker")
    forest(a, d, col, [-1, 0, 1], (-1.1, 1.65), "Difference (SD)")
for i, (v, col, name) in enumerate(
    [
        (tab("effects").query("model=='Adjusted' and tissue=='Margin'"), BLUE, "Resection margin"),
        (f, PURPLE, "Change in mediators"),
        (w, RED, "Adjusted mediators"),
    ]
):
    a = p.panel("JKL"[i], (61 * i, 199, 61, 41), name, (15, 9, 4, 12))
    t = v[v.marker.eq(med)].set_index("endpoint").loc[["any", "moderate", "ileal"]]
    t.index = ["> i0", "≥ i2", "≥ i2b"]
    forest(
        a,
        t,
        col,
        [0, 0.5, 1] if i != 1 else [0, 0.5, 1, 1.5],
        [-0.26, 1.14] if i != 1 else [-0.12, 1.65],
        "Difference (SD)",
    )
p.save()
print(qa_pdf.audit("S63", p.dir.parent)[0][:20])
