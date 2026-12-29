from himofig import *
import qa_pdf
from matplotlib.colors import LinearSegmentedColormap

Q = Path(__file__).resolve().parent / "private"


def table(k):
    return pd.read_table(Q.parent / "public" / ("History25_" + k + ".tsv"))


P = Page("S68", 244)


def rows(a, labels):
    a.set_yticks(np.arange(len(labels)), labels)
    a.set_ylim(len(labels) - 0.48, -0.52)
    a.tick_params(axis="y", length=0)
    a.spines["left"].set_visible(False)


def bar(a, x, y, off=0, color=BLUE):
    a.plot([x.lo, x.hi], [y + off] * 2, lw=1.5, color=color, solid_capstyle="round")
    a.scatter(
        [x.beta], [y + off], s=17, fc=color if x.q < 0.05 else "white", ec=color, lw=1.1, zorder=4
    )


def small(x):
    return "<0.001" if x < 0.001 else ("%.3f" % x)


def forest(a, t, n, xlim, ticks, label, c):
    rows(a, n)
    a.set_xlim(*xlim)
    a.set_xticks(ticks)
    a.axvline(0, c="k", lw=0.7, ls=":")
    for i, v in enumerate(t.itertuples()):
        bar(a, v, i, 0, c)
        a.text(1.07, i, small(v.q), ha="center", va="center", transform=a.get_yaxis_transform())
    a.text(
        1.07, -0.95, "q", ha="center", va="center", transform=a.get_yaxis_transform(), weight="bold"
    )
    a.set_xlabel(label)


def key(a, labels, colors, y=1.11):
    for lab, c in zip(labels, colors):
        a.plot([], [], ls="", marker="s", ms=6, color=c, label=lab)
    a.legend(
        loc="center",
        bbox_to_anchor=(0.49, y),
        handlelength=0.9,
        handletextpad=0.3,
        ncol=len(labels),
        columnspacing=1.1,
        fontsize=9,
    )


m = pd.read_pickle(Q / "matched.pkl")[0]
a = P.panel("A", (0, 0, 83, 53), "219 inactive sites in 122 people", (24, 14, 6, 11))
counts = m.groupby(["study", "prior"]).size().unstack().astype(int)
rows(a, counts.index)
a.barh(range(4), counts[1], height=0.67, color=PURPLE)
a.barh(range(4), counts[0], left=counts[1], height=0.67, color=PAL[14])
for i, v in enumerate(counts.sum(1)):
    a.text(v + 2, i, str(v), va="center")
key(a, ["Prior activity", "Quiet at both"], [PURPLE, PAL[14]], 1.12)
a.set_xlim(0, 149)
a.set_xticks([0, 40, 80, 120])
a.set_xlabel("Sites at first follow-up")
a = P.panel("B", (83, 0, 100, 53), "Expression gap by site history", (30, 14, 11, 11))
tr = table("trajectory").set_index(["contrast", "feature"])
markers = [
    "Epithelial injury",
    "IFN response",
    "Neutrophils",
    "S100 response",
    "Regenerative keratins",
    "Gland repair",
    "Mucus",
]
labs = ["Injury", "IFN", "Neutrophils", "S100", "Keratins", "Gland RNA", "Mucus"]
rows(a, labs)
for i, t in enumerate(markers):
    v = tr.loc["Baseline", t].beta
    z = tr.loc["Index", t]
    a.plot([v, z.beta], [i] * 2, color="#8a999f", lw=1.2)
    a.scatter([v, z.beta], [i] * 2, s=19, fc=[RED, BLUE], ec="white", lw=0.35, zorder=3)
    a.text(1.07, i, small(z.q), ha="center", va="center", transform=a.get_yaxis_transform())
a.text(1.07, -1.1, "q", weight="bold", transform=a.get_yaxis_transform(), ha="center", va="center")
a.set_xlim(0, 1.1)
a.set_xticks([0, 0.25, 0.5, 0.75, 1], ["0", "0.25", "0.5", "0.75", "1"])
a.set_xlabel("Prior minus quiet (SD)")
for c, label in [(RED, "Baseline"), (BLUE, "Inactive")]:
    a.plot([], [], ls="", marker="o", ms=5, color=c, label=label)
a.legend(loc="center", bbox_to_anchor=(0.42, 1.12), handlelength=0.8, ncol=2, columnspacing=1)
a = P.panel("C", (0, 53, 90, 55), "Gland RNA at inactive sites", (25, 10, 12, 11))
st = table("programs")
st = st[st.program == "Gland repair"].set_index("contrast")
order = ["All", "Bulk", "GSE100833", "GSE112366", "GSE282122", "Other studies", "Paired"]
forest(
    a,
    st.loc[order],
    ["All four", "Bulk RNA", "GSE100833", "GSE112366", "GSE282122", "Other three", "Within person"],
    (-0.2, 1.03),
    [0, 0.3, 0.6, 0.9],
    "Prior minus quiet (SD)",
    PURPLE,
)
a = P.panel("D", (90, 53, 93, 55), "Gland RNA versus injury over time", (25, 10, 12, 11))
st = table("differences")
st = st[st.feature == "Gland repair vs Epithelial injury"].set_index("contrast")
forest(
    a,
    st.loc[order],
    ["All four", "Bulk RNA", "GSE100833", "GSE112366", "GSE282122", "Other three", "Within person"],
    (-0.46, 2),
    [0, 0.5, 1, 1.5, 2],
    "Difference in change (SD)",
    TEAL,
)
a = P.panel("E", (0, 108, 90, 81), "RNA at previously active sites", (23, 14, 4, 9))
g = table("genes")
top = g[(g.contrast == "All") & (g.q < 0.05)].sort_values("beta", ascending=False).gene
order = ["All", "GSE100833", "GSE112366", "GSE282122", "Paired", "Later bulk"]
y = g.pivot(index="gene", columns="contrast", values="beta").loc[top, order]
q = g.pivot(index="gene", columns="contrast", values="q").loc[top, order]
cm = LinearSegmentedColormap.from_list("D", [BLUE, "#fffdfa", RED])
im = a.imshow(y, vmin=-1, vmax=1, cmap=cm, aspect="auto", interpolation="nearest")
for i, j in zip(*np.where(q < 0.05)):
    a.scatter(j, i, s=8, color="black", lw=0)
a.set_yticks(range(len(top)), top)
a.set_xticks(range(6), ["All", "W6", "W8", "TNF", "Pair", "Late"])
a.tick_params(length=0)
a.spines[["left", "bottom"]].set_visible(False)
for x in np.arange(0.5, 6):
    a.axvline(x, lw=0.6, color="white")
for x in np.arange(0.5, len(top)):
    a.axhline(x, lw=0.55, color="white")
cb = P.sub((51, 115.8, 24, 2.8))
cb.imshow(np.arange(200).reshape(1, -1), cmap=cm, aspect="auto")
cb.set_axis_off()
for x, lab, ha in [(-0.05, "−1", "right"), (1.05, "1 SD", "left")]:
    cb.text(x, 0.5, lab, va="center", ha=ha, transform=cb.transAxes)
a = P.panel("F", (90, 108, 93, 81), "RNA sources in inactive mucosa", (21, 16, 5, 11))
z = table("source")
z = z[(z.visit == "Index") & (z.history == "Overall")].pivot(
    index="gene", columns="origin", values="share"
)
targets = [
    "SPINK4",
    "TFF2",
    "MUC5AC",
    "S100P",
    "TFF1",
    "KRT23",
    "KRT7",
    "KRT17",
    "LCN2",
    "REG1A",
    "DUOX2",
]
v = z.loc[targets]
x = v["MUC2+ goblet"].values
y = v["Epithelial"].values + v["TPH1+ epithelial"].values
l = range(len(x))
rows(a, targets)
a.barh(l, x * 100, color=PURPLE, height=0.72)
a.barh(l, y * 100, left=x * 100, color=GOLD, height=0.72)
a.barh(l, (1 - x - y) * 100, left=(x + y) * 100, color=PAL[15], height=0.72)
key(a, ["Goblet", "Other epith.", "Rest"], [PURPLE, GOLD, PAL[15]], 1.095)
a.set_xlim(0, 100)
a.set_xlabel("Share of captured UMIs (%)")
a = P.panel("G", (0, 189, 90, 55), "Within epithelial cells", (22, 14, 4, 11))
z = table("cell").set_index(["origin", "feature"])
cols = ["Regenerative keratins", "Gland repair", "Mucus", "Epithelial injury"]
rows(a, ["Keratins", "Gland RNA", "Mucus", "Injury"])
a.axvline(0, c="black", lw=0.6, ls=":")
for s, off, c in [("Epithelial", -0.16, TEAL), ("MUC2+ goblet", 0.16, PURPLE)]:
    for i, n in enumerate(cols):
        bar(a, z.loc[s, n], i, off, c)
key(a, ["All epithelial", "MUC2+ goblet"], [TEAL, PURPLE], 1.135)
a.set_xlim(-0.8, 1.72)
a.set_xticks([-0.5, 0, 0.5, 1, 1.5])
a.set_xlabel("Prior minus quiet, log2(CPM + 1)")
a = P.panel("H", (90, 189, 93, 55), "Activity at the next visit", (23, 10, 12, 11))
st = table("outcome").set_index("program")
forest(
    a, st.loc[markers], labs, (-32, 43), [-30, -15, 0, 15, 30], "Risk difference (pp per SD)", BLUE
)
P.save()
issues, docs, images = qa_pdf.audit("S68", P.dir.parent)
(Q / "audit.json").write_text(
    json.dumps({"issues": issues, "docs": docs, "images": images}, indent=2, default=str)
)
print(issues[:16])
