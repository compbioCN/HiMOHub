"""S71 at print size, independent vector panels and composite."""

from himofig import *
from matplotlib.ticker import MaxNLocator
import qa_pdf

D = HERE / "select26"
O = D / "public"
Q = D / "private"


def table(n):
    return pd.read_table(O / ("Select26_" + n + ".tsv"))


d, a, b, u, v = pd.read_pickle(Q / "paired.pkl")
r = table("paired")
p = Page("S71", 245)
top = r[(r.model == "Paired") & (r.program == "Adhesion")].set_index("term")
for i, (target, ec) in enumerate(
    [("IgG", "CA4"), ("IgG", "Venous"), ("IL1B", "CA4"), ("IL1B", "Venous")]
):
    name = "CA4+ ECs" if ec == "CA4" else "Venous ECs"
    start = [0, 51, 91, 142][i]
    wid = [51, 40, 51, 41][i]
    ax = p.panel("ABCD"[i], (start, 0, wid, 56), name, ((15 if i % 2 == 0 else 4), 13, 3, 14))
    z = v - u
    x = z[ec + " | Adhesion"]
    y = z[target]
    col = PURPLE if ec == "CA4" else TEAL
    val = top.loc[ec + "–" + target]
    ax.scatter(x, y, s=17, fc=col, ec="black", lw=0.28)
    xx = np.linspace(x.min(), x.max(), 10)
    ax.plot(xx, np.polyval(np.polyfit(x, y, 1), xx), c=col, lw=1.3)
    ax.axhline(0, c="black", lw=0.45, ls=":", zorder=-1)
    ax.axvline(0, c="black", lw=0.45, ls=":", zorder=-1)
    ax.set_xlim(-4.2, 4.2)
    ax.set_xticks([-3, 0, 3])
    ax.set_ylim((-52, 40) if target == "IgG" else (-42, 64))
    ax.set_yticks([-40, -20, 0, 20, 40] if target == "IgG" else [-40, -20, 0, 20, 40, 60])
    if not i % 2:
        ax.set_ylabel("Δ " + target + " fraction (pp)")
    else:
        ax.tick_params(labelleft=False)
    ax.set_xlabel("Δ adhesion")
    q = "q < 0.001" if val.q < 0.001 else f"q = {val.q:.3f}"
    ax.text(0.5, 1.06, f"r = {val.beta:.2f}, {q}", transform=ax.transAxes, ha="center", va="bottom")


def forest(ax, z, labels, colors, xlabel, first, sep=(), xlim=None):
    ax.axvline(0, c="black", lw=0.65, ls=":")
    for j, row in enumerate(z.itertuples()):
        col = colors[j]
        ax.plot([row.lo, row.hi], [j, j], lw=1.25, c=col)
        ax.plot(row.beta, j, marker="o", mfc=col if row.q < 0.05 else "white", mec=col, ms=4.5)
    for j in sep:
        ax.axhline(j - 0.5, color="#ced8db", lw=0.6, zorder=-1)
    ax.set_yticks(range(len(z)), labels if first else [""] * len(z))
    ax.tick_params(axis="y", length=0)
    ax.spines["left"].set_visible(False)
    ax.set_ylim(len(z) - 0.5, -0.5)
    ax.xaxis.set_major_locator(MaxNLocator(4))
    if xlim:
        ax.set_xlim(*xlim)
    ax.set_xlabel(xlabel)


terms = ["IgG difference", "IL1B difference", "Interaction"]
titles = ["IgG plasma cells", "IL1B monocytes", "Interaction"]
axes = ["CA4 minus venous", "Venous minus CA4", "Difference in differences"]
genes = ["Adhesion", "Arrest", "Rolling", "VCAM1", "ICAM1", "SELE", "SELP", "Junctions", "CXCL9/10"]
labels = ["Adhesion", "ICAM/VCAM", "Selectins", *genes[3:]]
colors = [PURPLE, TEAL, BLUE]
models = ["Paired", "Adjusted", "Rank", "Depth", "Heavy chain", "SELP subset"]
choices = [
    "Matched",
    "Baseline",
    "Ranks",
    "Depth",
    "Heavy chain",
    "SELP+ only",
    "Equal UMI",
    "Within person",
]
for j, t in enumerate(terms):
    x = [0, 76, 129][j]
    w = [76, 53, 54][j]
    l = 27 if j == 0 else 4
    ax = p.panel("EFG"[j], (x, 56, w, 70), titles[j], (l, 10, 5, 14))
    val = r[(r.model == "Paired") & r.term.eq(t)].set_index("program").loc[genes]
    forest(ax, val, labels, [colors[j]] * len(val), axes[j], j == 0, [3, 7], (-0.88, 1.20))
    ax.set_xticks([-0.5, 0, 0.5, 1])
    ax = p.panel(
        "HIJ"[j],
        (x, 126, w, 60),
        "IgG contrast" if j == 0 else "IL1B contrast" if j == 1 else "Interaction",
        (l, 8, 5, 14),
    )
    a1 = r[r.program.eq("Adhesion") & r.term.eq(t)].set_index("model").loc[models]
    a2, a3 = [table(k).query('program=="Adhesion" and term==@t') for k in ["depth", "within"]]
    val = pd.concat([a1, a2, a3])
    forest(
        ax,
        val,
        choices,
        [colors[j]] * len(val),
        "Correlation difference",
        j == 0,
        [4, 7],
        (-0.65, 1.13) if j != 2 else (-0.25, 1.54),
    )
    ax.set_xticks([-0.5, 0, 0.5, 1] if j != 2 else [0, 0.5, 1, 1.5])
s = table("chains").query("program=='Adhesion' and measure=='Contribution'").set_index("term")
ax = p.panel("K", (0, 186, 86, 59), "Contributions to the IgG contrast", (32, 9, 5, 14))
labels = ["IGHG2 group", "IGHG3 group", "IGHG1", "IGHG2", "IGHG3", "IGHG4", "Mixed"]
forest(
    ax,
    s.loc[labels],
    ["IGHG2+ clusters", "IGHG3+ clusters", "IGHG1", "IGHG2", "IGHG3", "IGHG4", "Mixed"],
    [PURPLE] * 2 + [TEAL] * 5,
    "Contribution to Δr",
    True,
    [2],
)
ax = p.panel("L", (86, 186, 97, 59), "Cross-sectional comparisons", (36, 11, 6, 14))
t = (
    table("context")
    .query('program=="Adhesion"')
    .sort_values(["target", "project_number"], ascending=[False, True])
)
t = t.sort_values("target", key=lambda a: a.map({"IgG": 0, "IL1B": 1}), kind="stable")
lab = {6: "Gingiva", 13: "Skin", 35: "Carotid", 41: "Lung", 44: "Gut", 74: "Skin"}
ax.axvline(0, c="black", lw=0.65, ls=":")
names = []
for j, row in enumerate(t.itertuples()):
    names.append(row.target + " · " + lab[row.project_number] + " " + str(row.project_number))
    ax.plot([row.CA4, row.Venous], [j, j], lw=1.1, c="black")
    ax.plot(row.CA4, j, "o", mfc=PURPLE, mec=PURPLE, ms=4.4, label="CA4+" if j == 0 else None)
    ax.plot(row.Venous, j, "s", mfc=TEAL, mec=TEAL, ms=4, label="Venous" if j == 0 else None)
ax.set_ylim(len(t) - 0.5, -0.5)
ax.set_yticks(range(len(t)), names)
ax.spines["left"].set_visible(False)
ax.axhline(2.5, c="#ced8db", lw=0.7)
ax.set_xlim(-0.67, 0.77)
ax.set_xticks([-0.5, 0, 0.5])
ax.tick_params(axis="y", length=0)
ax.set_xlabel("Adjusted rank correlation")
ax.legend(
    ncol=2,
    loc="lower center",
    bbox_to_anchor=(0.48, 0.99),
    frameon=False,
    borderaxespad=0,
    columnspacing=0.8,
    handlelength=1,
    handletextpad=0.4,
)
p.save()
print(qa_pdf.audit("S71", HERE / "output")[0][:25])
