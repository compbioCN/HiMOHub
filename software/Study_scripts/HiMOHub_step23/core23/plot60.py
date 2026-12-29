from art import *

p = Page("S60", 242)


def r(key):
    a = read("Matrix23_" + key)
    return a[a.panel.eq("Common")] if "panel" in a else a


t = r("studies")
v = r("pooled")
g = r("by_gene")
h = r("arms")
o = ["Skin", "Joint", "Gut", "All"]
col = dict(zip(o, [PURPLE, TEAL, RED, BLUE]))
rows = t.study.unique()
terms = ["Mediators", "Matrix", "Difference"]
allv = v[(v.model == "Paired") & (v.organ == "All")].set_index("marker")
for i, term in enumerate(terms):
    a = p.panel(
        "ABC"[i],
        (61 * i, 0, 61, 90),
        ["Inflammatory mediators", "Matrix genes", "Matrix minus mediators"][i],
        (21, 9, 4, 12),
    )
    m = t[t.marker.eq(term)]
    u = pd.concat([m, allv.loc[[term]]])
    forest(
        a,
        u,
        [*rows, "All"],
        [col[j] for j in u.organ],
        "Change (SD)" if i < 2 else "Gap in change (SD)",
        [15],
    )
    for k in [6.5, 11.5, 14.5]:
        a.axhline(k, lw=0.5, color="#ccc8d3", zorder=-1)
a = p.panel("D", (0, 90, 92, 93), "Gene expression by study", (21, 17, 3, 18))
heat(
    p,
    a,
    g,
    "gene",
    ["IL6", "CXCL1", "CCL2", "MMP3", "COL1A1", "COL1A2", "COL6A1", "DCN", "LUM"],
    rows,
    (31, 97, 28, 2.6),
    2,
    (4,),
    (7, 12),
    55,
)
a = p.panel("E", (92, 90, 91, 45), "Joint changes across tissues", (17, 9, 4, 12))
x = t.pivot(index=["study", "organ"], columns="marker", values="beta").reset_index()
a.axhline(0, c="black", ls=":", lw=0.7)
for l0, mk in zip(o, ["o", "^", "s"]):
    b = x[x.organ == l0]
    a.scatter(
        b.Mediators,
        b.Matrix,
        s=27,
        marker=mk,
        color=col[l0],
        label=l0,
        edgecolors="white",
        linewidths=0.35,
    )
a.set_xlabel("Mediator change (SD)")
a.set_ylabel("Matrix (SD)")
a.legend(loc="upper right", handlelength=0.8, labelspacing=0.25)
a.set_xlim(-1.65, 0.16)
a.set_ylim(-0.52, 1.65)
a = p.panel("F", (92, 135, 91, 48), "Matrix minus mediators by tissue", (15, 8, 19, 12))
u = v[(v.marker == "Difference") & (v.model == "Paired")].set_index("organ").loc[o]
forest(a, u, o, [col[i] for i in o], "Gap in change (SD)", [3])
for i, b in enumerate(u.itertuples()):
    a.text(
        1.02,
        i,
        "q < 0.001" if b.q < 0.001 else "q = %.3f" % b.q,
        va="center",
        transform=a.get_yaxis_transform(),
    )
a = p.panel("G", (0, 183, 66, 59), "Active vs placebo", (21, 9, 4, 12))
m = h[h.marker.eq("Difference")]
u = pd.concat([m, v[v.marker.eq("Difference") & v.model.eq("Placebo") & v.organ.eq("All")]])
forest(a, u, [*m.study, "All"], [col[j] for j in u.organ], "Difference in gap (SD)", [6])
a = p.panel("H", (66, 183, 59, 59), "Lesion vs reference", (21, 9, 4, 12))
u = v[v.marker.eq("Difference") & ~v.model.isin(["Paired", "Placebo"])]
forest(a, u, ["Initial", "Late / BL", "Late / NL"], [BLUE, PURPLE, TEAL], "Skin gap (SD)")
a = p.panel("I", (125, 183, 58, 59), "Individual genes", (16, 9, 5, 12))
u = r("single").query("organ=='All'").sort_values("beta")
forest(a, u, u.gene, [BLUE if i < 0 else RED for i in u.beta], "Change (SD)")
done(p)
