from himofig import *
import qa_pdf
from matplotlib.colors import LinearSegmentedColormap

Q = Path(__file__).resolve().parent / "private"


def table(k):
    return pd.read_table(Q.parent / "public" / ("Skin26_" + k + ".tsv"))


P = Page("S72", 244)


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
        a.text(1.105, i, small(v.q), ha="center", va="center", transform=a.get_yaxis_transform())
    a.text(
        1.105,
        -0.95,
        "q",
        ha="center",
        va="center",
        transform=a.get_yaxis_transform(),
        weight="bold",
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


s = table("programs")
terms = [
    "Epidermal defense",
    "Reactive keratins",
    "Proliferation",
    "Inflammatory RNA",
    "IFN response",
    "T cell markers",
    "Residency markers",
    "Intestinal keratin set",
]
names = [
    "Defense",
    "Keratins",
    "Proliferation",
    "Inflammation",
    "IFN",
    "T cells",
    "Residency",
    "Gut keratins",
]
a = P.panel("A", (0, 0, 91, 59), "Lesional versus nonlesional skin", (24, 14, 14, 11))
tr = s[(s.scope == "All") & (s.arm == "Active")].set_index(["endpoint", "feature"])
rows(a, names)
for i, t in enumerate(terms):
    v = tr.loc["Baseline", t].beta
    z = tr.loc["Follow-up", t]
    a.plot([v, z.beta], [i] * 2, color="#8a999f", lw=1.25)
    a.scatter([v, z.beta], [i] * 2, s=20, fc=[RED, BLUE], ec="white", lw=0.35, zorder=3)
    a.text(1.10, i, small(z.q), ha="center", va="center", transform=a.get_yaxis_transform())
a.text(1.10, -1, "q", ha="center", va="center", transform=a.get_yaxis_transform(), weight="bold")
a.set_xlim(-0.03, 1.23)
a.set_xticks([0, 0.3, 0.6, 0.9, 1.2])
a.set_xlabel("Paired difference (SD)")
for c, label in [(RED, "Baseline"), (BLUE, "Week 12 or 16")]:
    a.plot([], [], ls="", marker="o", ms=5, color=c, label=label)
a.legend(loc="center", bbox_to_anchor=(0.42, 1.125), handlelength=0.8, ncol=2, columnspacing=1)
a = P.panel("B", (91, 0, 92, 59), "Nonlesional response to treatment", (24, 13, 14, 11))
t = s[(s.scope == "All") & (s.arm == "Difference") & (s.endpoint == "Reference change")].set_index(
    "feature"
)
forest(
    a, t.loc[terms], names, (-1.8, 0.6), [-1.5, -1, -0.5, 0, 0.5], "Change vs placebo (SD)", TEAL
)
a = P.panel("C", (0, 59, 91, 60), "Defense relative to other programs", (24, 14, 5, 11))
vs = ["Reactive keratins", "Proliferation", "Inflammatory RNA", "IFN response"]
rows(a, names[1:5])
c = table("contrast")
c = c[(c.scope == "All") & (c.endpoint == "Gap change")].set_index(["arm", "feature"])
a.axvline(0, color="k", lw=0.6, ls=":")
for group, offset, col in [
    ("Active", -0.24, RED),
    ("Placebo", 0, BLUE),
    ("Difference", 0.24, PURPLE),
]:
    for i, n in enumerate(vs):
        bar(a, c.loc[group, "Epidermal defense vs " + n], i, offset, col)
key(a, ["Active", "Placebo", "Difference"], [RED, BLUE, PURPLE], 1.10)
a.set_xlim(-0.75, 1.4)
a.set_xticks([-0.5, 0, 0.5, 1])
a.set_xlabel("Difference in gap change (SD)")
a = P.panel("D", (91, 59, 92, 60), "Local expression at follow-up", (25, 14, 7, 8))
g = table("genes")
g = g[(g.endpoint == "Follow-up") & (g.arm == "Active")]
gene = [
    "S100A7",
    "S100A8",
    "S100A9",
    "PI3",
    "LCN2",
    "SERPINB3",
    "SERPINB4",
    "KRT6A",
    "KRT6B",
    "KRT16",
]
scopes = ["All", "GSE201827", "GSE130588", "GSE140684"]
y = g.pivot(index="feature", columns="scope", values="beta").loc[gene, scopes]
q = g.pivot(index="feature", columns="scope", values="q").loc[gene, scopes]
cm = LinearSegmentedColormap.from_list("D", [BLUE, "#fffdfa", RED])
a.imshow(y, vmin=-1, vmax=1, cmap=cm, aspect="auto", interpolation="nearest")
for i, j in zip(*np.where(q < 0.05)):
    a.scatter(j, i, s=9, color="black", lw=0)
a.set_yticks(range(len(gene)), gene)
a.set_xticks(range(4), ["All", "SEC", "DUP", "UST"])
a.tick_params(length=0)
a.spines[["left", "bottom"]].set_visible(False)
for i in np.arange(0.5, 4):
    a.axvline(i, lw=0.6, color="white")
for i in np.arange(0.5, len(gene)):
    a.axhline(i, lw=0.55, color="white")
cb = P.sub((131, 66.7, 25, 2.7))
cb.imshow(np.arange(200).reshape(1, -1), cmap=cm, aspect="auto")
cb.set_axis_off()
for x, lab, ha in [(-0.05, "−1", "right"), (1.05, "1 SD", "left")]:
    cb.text(x, 0.5, lab, va="center", ha=ha, transform=cb.transAxes)
a = P.panel("E", (0, 119, 91, 63), "Choice of nonlesional reference", (23, 15, 14, 12))
h = table("references")
h = h[h.feature == "Epidermal defense"].set_index(["study", "arm"])
v = h.loc[
    [
        ("All", "Active"),
        ("GSE201827", "Active"),
        ("GSE130588", "Active"),
        ("GSE140684", "Active"),
        ("All", "Placebo"),
    ]
]
rows(a, ["Active (55)", "SEC (33)", "DUP (14)", "UST (8)", "Placebo (38)"])
col = [RED, PURPLE, GOLD, PAL[15]]
base = np.zeros(len(v))
for j, k in enumerate(["above_both", "above_current", "above_original", "below_both"]):
    size = v[k].values / v.people.values * 100
    a.barh(range(len(v)), size, height=0.68, left=base, color=col[j])
    base += size
for i, z in enumerate(v.itertuples()):
    a.text(1.10, i, small(z.q), ha="center", va="center", transform=a.get_yaxis_transform())
a.text(1.10, -1, "q", ha="center", va="center", transform=a.get_yaxis_transform(), weight="bold")
key(a, ["Both", "Now", "Start", "Neither"], col, 1.105)
a.set_xlim(0, 100)
a.set_xticks([0, 25, 50, 75, 100])
a.set_xlabel("Higher defense score (%)")
a = P.panel("F", (91, 119, 92, 63), "Secukinumab through week 52", (15, 15, 7, 12))
t = s[s.scope == "52 weeks"].set_index(["feature", "endpoint"])
a.axhline(0, ls=":", lw=0.65, c="black")
xx = np.arange(3)
for k, n, col, off in zip(terms, names, [RED, BLUE, TEAL], [-0.065, 0, 0.065]):
    q = t.loc[k].loc[["Baseline", "Follow-up", "Week 52"]]
    a.plot(xx + off, q.beta, color=col, lw=1.35)
    a.vlines(xx + off, q.lo, q.hi, color=col, lw=0.85)
    a.scatter(xx + off, q.beta, fc=np.where(q.q < 0.05, col, "white"), ec=col, s=18, zorder=4)
key(a, names[:3], [RED, BLUE, TEAL], 1.12)
a.set_ylabel("Site gap (SD)")
a.set_xlim(-0.25, 2.25)
a.set_xticks(xx, ["0", "12", "52"])
a.set_xlabel("Week")
a.set_ylim(-0.55, 1.65)
a.set_yticks([-0.5, 0, 0.5, 1, 1.5])
a = P.panel("G", (0, 182, 91, 62), "PASI75 responders at week 12", (27, 12, 13, 12))
v = table("external")
v = v[
    (v.study == "Pooled") & (v.endpoint == "Vs baseline reference") & (v.group == "PASI75")
].set_index("feature")
forest(
    a,
    v.loc[terms[:3] + [terms[-1], "Defense vs keratins", "Defense vs proliferation"]],
    names[:3] + ["Gut keratins", "D vs keratins", "D vs cycling"],
    (-0.6, 0.76),
    [-0.4, 0, 0.4],
    "Vs baseline control (SD)",
    BLUE,
)
a = P.panel("H", (91, 182, 92, 62), "Resolved epidermis in psoriasis", (26, 12, 14, 12))
t = table("resolved")
t = t[t.family == "Panel"]
forest(
    a,
    t,
    ["Defense", "Interferon", "T cell effector", "Residency", "Type 17", "Lipid genes"],
    (-1.85, 1.55),
    [-1.5, -0.75, 0, 0.75, 1.5],
    "Resolved vs nonlesional (log2)",
    PURPLE,
)
P.save()
issues, docs, images = qa_pdf.audit("S72", P.dir.parent)
(Q / "audit.json").write_text(
    json.dumps({"issues": issues, "docs": docs, "images": images}, indent=2, default=str)
)
print(issues[:16])
