from art import *

p = Page("F8", 246)
rows = []


def put(letter, z, u, src, n="people"):
    for t, b in z.iterrows():
        rows.append(
            dict(
                panel=letter,
                contrast=str(t) if not isinstance(t, tuple) else " / ".join(t),
                units=u,
                people_or_units=b.get(n),
                beta=b.beta,
                lo=b.lo,
                hi=b.hi,
                p=b.p,
                q=b.q,
                source=src,
            )
        )


a = p.panel("A", (0, 0, 63, 59), "Intestinal endothelium", (23, 9, 4, 14))
d = data("local").set_index("measure")
z = d.loc[
    [
        "All EC | " + t
        for t in ["Adhesion", "Rolling", "Arrest", "CXCL9/10", "Junctions", "Endothelium"]
    ]
]
forest(
    a,
    z,
    ["Adhesion", "Selectins", "ICAM/VCAM", "CXCL9/10", "Junctions", "EC genes"],
    [BLUE, BLUE, BLUE, RED, PURPLE, PURPLE],
    "Difference (log2)",
    emph=(0,),
)
put("A", z, "log2", "Vessel25_local")
a = p.panel("B", (63, 0, 62, 59), "Immune composition", (23, 9, 4, 14))
z = d.loc[["Pan-immune", "Myeloid", "Plasma", "IL1B", "IgG", "Treg"]]
forest(
    a,
    z,
    ["Leukocytes", "Myeloid", "Plasma", "IL1B", "IgG", "Treg"],
    [BLUE, TEAL, PURPLE, TEAL, PURPLE, RED],
    "Difference (pp)",
    emph=(1,),
)
put("B", z, "pp", "Vessel25_local")
a = p.panel("C", (125, 0, 58, 59), "Endothelial subsets", (16, 15, 3, 17))
m = data("atlas_local").query('model=="Paired" and program=="Adhesion"')
mat(
    p,
    a,
    m,
    "subset",
    "measure",
    ["All EC", "CA4", "Venous"],
    ["Myeloid", "IL1B", "IgG", "Treg"],
    ["All EC", "CA4", "Venous"],
    ["Myeloid", "IL1B", "IgG", "Treg"],
    (148, 6.5, 29, 2.3),
    "r",
    lim=0.9,
)
put(
    "C",
    m.query("measure!='Heavy IgG'").set_index(["subset", "measure"]),
    "r",
    "Vessel25_atlas_local",
)
for tag, xx, lin, out, title, yl, cl in [
    ("D", 0, "All EC", "IL1B", "IL1B monocytes", "IL1B change (pp)", TEAL),
    ("E", 61, "CA4", "IgG", "IgG plasma cells", "IgG change (pp)", PURPLE),
]:
    a = p.panel(tag, (xx, 59, 61, 61), title, (15, 14, 5, 13))
    z = m.query("subset==@lin and measure==@out").set_index(["subset", "measure"])
    xy = pd.read_pickle(Q / "links.pkl")[lin, "Adhesion", out]
    assert abs(xy.corr().iloc[0, 1] - z.beta.iloc[0]) < 1e-7
    scatter(a, xy, cl, ("EC" if tag == "D" else "CA4") + " adhesion change", yl, z.q.iloc[0])
    put(tag, z, "r", "Vessel25_atlas_local")
a = p.panel("F", (122, 59, 61, 61), "Myeloid RNA in tissue", (15, 14, 6, 13))
s = (
    data("studies")
    .query('arm=="Active" and model=="Paired" and immune=="Myeloid"')
    .pivot(index="study", columns="vascular", values="beta")[["Junctions", "Adhesion"]]
)
b = (
    data("differences")
    .query("measure=='Myeloid' and contrast=='Adhesion minus Junctions'")
    .set_index("contrast")
)
assert len(s) == 15 and (s.Adhesion > s.Junctions).all()
dotpairs(a, s, s.columns, [PURPLE, BLUE], "Correlation (r)")
note(a, "15 studies, " + qlab(b.q.iloc[0]))
put("F", b, "Fisher z", "Vessel25_differences")
a = p.panel("G", (0, 120, 64, 63), "Single-cell projects", (23, 10, 4, 13))
z = (
    data("atlas_summary")
    .query(
        'scope=="All" and tech=="cell" and subset=="All EC" and model=="Group-adjusted" and measure=="IL1B"'
    )
    .set_index("program")
    .loc[["Adhesion", "Rolling", "Arrest", "Junctions", "CXCL9/10", "Gap"]]
)
forest(
    a,
    z,
    ["Adhesion", "Selectins", "ICAM/VCAM", "Junctions", "CXCL9/10", "J − A"],
    [BLUE, BLUE, BLUE, PURPLE, RED, TEAL],
    "IL1B fraction (r)",
)
put("G", z, "rank r", "Vessel25_atlas_summary")
a = p.panel("H", (64, 120, 59, 63), "Renal C1Q neighbours", (15, 14, 4, 14))
t = data("Space25_radii").query("marker=='CD74' and partner=='C1Q Mac' and band!='Gap'")
for j, (lab, nm, cl) in enumerate([("Disease", "LN", RED), ("Reference", "Control", BLUE)]):
    z = t.query("group==@lab").set_index("band").loc[["0-20", "20-40", "40-60"]]
    x = np.arange(3) + (-0.055 + 0.11 * j)
    a.plot(x, z.beta, c=cl, label=nm, marker="o", zorder=3)
    for xx, (band, b) in zip(x, z.iterrows()):
        a.plot([xx, xx], [b.lo, b.hi], c=cl)
    put("H", z.assign(group=nm).set_index("group", append=True), "pp", "Space25_radii", "units")
a.axhline(0, c="k", ls=":", lw=0.6)
a.set_xticks(range(3), ["0–20", "20–40", "40–60"])
a.set_xlim(-0.4, 2.4)
a.set_xlabel("Distance (µm)")
a.set_ylabel("CD74 contrast (pp)")
a.legend(
    loc="lower center",
    bbox_to_anchor=(0.43, 1),
    ncol=2,
    handlelength=1,
    columnspacing=0.75,
    borderaxespad=0,
)
a = p.panel("I", (123, 120, 60, 63), "RNA sources", (23, 10, 4, 14))
src = (
    data("Origin25_shares")
    .query("level=='Lineage' and program=='Inflammatory pool' and term=='Share'")
    .set_index(["contrast", "source"])
)
z = src.loc[
    [("IBD IN", x) for x in ["Fibroblast", "MonoMac", "Endothelial"]]
    + [("PsO week 28", x) for x in ["Epithelial", "T", "DC"]]
]
forest(
    a,
    z,
    ["Fibroblast", "Myeloid", "EC", "Epithelial", "T cells", "DC"],
    [RED] * 3 + [PURPLE] * 3,
    "RNA share (pp)",
)
a.axhline(2.5, color="k", lw=0.55, ls=":")
a.text(0.96, 0.9, "Gut", ha="right", transform=a.transAxes)
a.text(0.96, 0.075, "Skin", ha="right", transform=a.transAxes)
put("I", z, "pp", "Origin25_shares", "n0")
a = p.panel("J", (0, 183, 65, 63), "Collagen and C1q RNA", (20, 9, 5, 14))
z = (
    data("matrix_summary")
    .query("arm=='Active' and measure=='Collagen minus C1q'")
    .set_index("tissue")
    .loc[org]
)
forest(
    a,
    z,
    ["Skin", "Synovium", "Gut", "Pooled"],
    list(colors.values()),
    "Collagen − C1q (SD)",
    emph=(3,),
)
put("J", z, "SD", "Vessel25_matrix_summary")
a = p.panel("K", (65, 183, 56, 63), "Intestinal history", (14, 15, 5, 14))
z = data("History25_trajectory").query("contrast!='Change'").set_index(["feature", "contrast"])
for j, (label, feat, cl) in enumerate(
    zip(
        ["Injury", "IFN", "Gland"],
        ["Epithelial injury", "IFN response", "Gland repair"],
        [RED, BLUE, TEAL],
    )
):
    x = np.array([0, 1]) + 0.072 * (j - 1)
    v = z.loc[feat].loc[["Baseline", "Index"]]
    a.plot(x, v.beta, "o-", color=cl, label=label, ms=4)
    for xx, (tag, b) in zip(x, v.iterrows()):
        a.plot([xx, xx], [b.lo, b.hi], color=cl, lw=1)
    put(
        "K", v.assign(feature=label).set_index("feature", append=True), "SD", "History25_trajectory"
    )
a.set_xticks([0, 1], ["Baseline", "Inactive"])
a.set_xlim(-0.34, 1.32)
a.set_ylabel("Prior involvement (SD)")
a.set_ylim(-0.2, 1.5)
a.axhline(0, c="k", lw=0.55, ls=":")
a.legend(
    loc="lower center",
    bbox_to_anchor=(0.36, 1),
    ncol=3,
    columnspacing=0.6,
    handlelength=0.8,
    borderaxespad=0,
)
a = p.panel("L", (121, 183, 62, 63), "Gland vs injury RNA", (23, 9, 4, 14))
z = (
    data("History25_differences")
    .query("feature=='Gland repair vs Epithelial injury'")
    .set_index("contrast")
    .loc[["GSE100833", "GSE112366", "GSE282122", "Other studies", "Bulk", "Paired", "All"]]
)
forest(
    a,
    z,
    ["GSE100833", "GSE112366", "GSE282122", "Other three", "Bulk", "Within", "Pooled"],
    [BLUE, BLUE, TEAL, PURPLE, PURPLE, PURPLE, RED],
    "Change gap (SD)",
    emph=(6,),
)
put(
    "L",
    z.assign(people=z.index.map(data("History25_context").set_index("contrast").people)),
    "SD",
    "History25_differences",
)
pd.DataFrame(rows).to_csv(O / "Vessel25_focus.tsv", sep="\t", index=False, float_format="%.10g")
done(p)
