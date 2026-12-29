from graphics import *

p = Page("S64", 242)
a = p.panel("A", (0, 0, 94, 93), "Vascular genes in paired biopsies", (22, 17, 4, 18))
g = read("gene")
rows = g.study.unique()
heat(p, a, g, "term", glist, rows, (33, 7, 28, 2.6), 1.5, (4, 8), (7, 12))
a = p.panel("B", (94, 0, 89, 93), "Junctions minus adhesion", (22, 9, 6, 13))
u = read("trials").query('arm=="Active"')
m = read("pooled")
v = pd.concat(
    [u.query("term==@gaps[0]"), m.query("term==@gaps[0] and organ=='All' and estimand=='Paired'")]
)
forest(a, v, [*rows, "All"], [cols[x] for x in v.organ], "Difference in change (SD)", [15])
for j in [6.5, 11.5, 14.5]:
    a.axhline(j, c="#c4cadc", lw=0.5, zorder=-1)
a = p.panel("C", (0, 93, 56, 67), "Individual genes", (16, 10, 5, 13))
v = read("markers").query("organ=='All' and type=='gene'").set_index("term").loc[glist]
forest(a, v, glist, [TEAL] * 4 + [PURPLE] * 4 + [RED] * 2, "Change (SD)")
a = p.panel("D", (56, 93, 62, 67), "Tissue contrasts", (17, 10, 5, 13))
v = m.query("estimand=='Paired'").pivot(index=["organ", "term"], columns="estimand", values="beta")
w = m.query("estimand=='Paired' and term in @vess").set_index(["organ", "term"])
names = ["Skin", "Synovium", "Gut"]
a.axvline(0, lw=0.7, ls=":", c="k")
for j, (lab, co) in enumerate(zip(vess, [TEAL, PURPLE, RED])):
    for i, k in enumerate(tissue[:3]):
        r = w.loc[k, lab]
        y0 = 2 - i + (1 - j) * 0.2
        a.plot([r.lo, r.hi], [y0] * 2, lw=1, color=co)
        a.plot(
            r.beta,
            y0,
            "o",
            ms=4,
            mec=co,
            mfc=co if r.q < 0.05 else "white",
            label=lab if i == 0 else None,
        )
a.set_ylim(-0.43, 3.72)
a.set_yticks([2, 1, 0], names)
a.spines.left.set_visible(False)
a.tick_params(axis="y", length=0)
a.set_xlabel("Change (SD)")
a.legend(loc="upper left", handlelength=0.8, labelspacing=0.13)
a = p.panel("E", (118, 93, 65, 67), "Endothelial reference", (21, 10, 5, 13))
v = (
    read("markers")
    .query("organ=='All' and type=='reference'")
    .set_index("term")
    .loc[[k + " vs EC" for k in vess]]
)
u0 = m.query("estimand=='Paired' and organ=='All'").set_index("term").loc[vess + ["Endothelium"]]
forest(
    a,
    pd.concat([u0, v]),
    vess + ["EC genes", "Junc. − EC", "Adh. − EC", "CXCL − EC"],
    [TEAL, PURPLE, RED, BLUE, TEAL, PURPLE, RED],
    "Change (SD)",
)
a.axhline(3.5, color="k", lw=0.55)
a = p.panel("F", (0, 160, 60, 82), "Active vs placebo", (21, 10, 5, 14))
v = read("placebo").query("term==@gaps[0]")
v2 = m.query("term==@gaps[0] and organ=='All' and estimand=='Placebo'")
forest(
    a, pd.concat([v, v2]), [*v.study, "All"], [cols[i] for i in v.organ] + [BLUE], "Gap (SD)", [6]
)
a = p.panel("G", (60, 160, 61, 82), "Ileal resection", (19, 10, 4, 14))
u = read("res_changes")
t = ["Junctions", "Adhesion", "CXCL9/10", "Endothelium", "Vascular vs adhesion", "Vascular vs CXCL"]
labels = ["Junctions", "Adhesion", "CXCL9/10", "EC genes", "J − A", "J − CXCL"]
a.axvline(0, c="k", ls=":", lw=0.7)
for j, (k, co) in enumerate(zip(["i0", "i1 or higher"], [BLUE, RED])):
    for i, r in enumerate(u[u.endpoint == k].set_index("term").loc[t].itertuples()):
        yi = 5 - i + 0.18 * (1 - 2 * j)
        a.plot([r.lo, r.hi], [yi] * 2, c=co)
        a.plot(
            r.beta, yi, "o", mec=co, mfc=co if r.q < 0.05 else "white", label=k if i == 0 else None
        )
a.set_ylim(-0.5, 6.85)
a.set_yticks(range(5, -1, -1), labels)
a.set_xlabel("Change (SD)")
a.spines.left.set_visible(False)
a.tick_params(axis="y", length=0)
a.legend(loc="upper left", labelspacing=0.3, handlelength=1)
a = p.panel("H", (121, 160, 62, 82), "Month 6 endoscopy", (21, 18, 4, 15))
z = read("resection").rename(columns={"term": "row", "endpoint": "col"})
im = dots(
    a,
    z,
    ["any", "moderate", "ileal"],
    t + [x + " vs EC" for x in vess],
    ["≥i1", "≥i2", "i2b–4"],
    labels + ["J − EC", "A − EC", "CXCL − EC"],
    0.7,
    0,
)
cb(p, im, (151, 168, 23, 2.6), 0.7, "Gap (SD)")
done(p)
