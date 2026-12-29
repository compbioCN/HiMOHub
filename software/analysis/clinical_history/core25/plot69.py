from art import *

p = Page("S69", 246)
s = data("studies").query('arm=="Active" and model=="Paired"')
z = data("pooled").query('arm=="Active" and model=="Paired" and tissue=="All"')
studies = data("changes").study.unique().tolist()
a = p.panel("A", (0, 0, 97, 90), "Vascular and immune RNA", (23, 17, 5, 21))
mat(
    p,
    a,
    z,
    "vascular",
    "immune",
    vess,
    immune,
    vlab,
    ilabel,
    (33, 7, 32, 2.6),
    "r",
    lim=0.8,
    sep=[4, 9],
)
p.fig.text(0.505, 0.964, "• q < 0.05", ha="right")
a = p.panel("B", (97, 0, 86, 90), "Adhesion vs junctions", (24, 13, 5, 12))
note(a, "15 studies")
u = (
    data("differences")
    .query('contrast=="Adhesion minus Junctions"')
    .set_index("measure")
    .loc[immune]
)
forest(a, u, ilabel, [BLUE, PURPLE, PURPLE, TEAL, RED, TEAL, GOLD, BLUE], "Difference in Fisher z")
a = p.panel("C", (0, 90, 65, 96), "Treatment cohorts", (23, 18, 4, 19))
y = (
    s.query('vascular=="Vascular vs adhesion" and immune=="Pan-immune"')
    .set_index("study")
    .loc[studies]
)
forest(a, y, studies, [colors[k] for k in y.tissue], "J − A vs leukocytes (r)")
a.set_ylim(14.5, -0.5)
a.set_xticks([-1, -0.5, 0, 0.5])
a.set_xlim(-1.08, 0.68)
a = p.panel("D", (65, 90, 63, 96), "Remodelling and C1q", (3, 18, 3, 19))
s1 = data("matrix").query("arm=='Active'")
c = (
    data("changes")
    .query(
        "arm=='Active' and program in ['Junctions','Adhesion','Myeloid','Pan-immune','CXCL9/10']"
    )
    .rename(columns={"program": "measure"})
)
mat(
    p,
    a,
    pd.concat([s1, c]),
    "study",
    "measure",
    studies,
    ["Complement", "Collagen", "Junctions", "Adhesion", "Myeloid", "Pan-immune", "CXCL9/10"],
    [""] * 15,
    ["C1q", "Collagen", "Junctions", "Adhesion", "Myeloid", "Immune", "CXCL9/10"],
    (86, 97, 29, 2.6),
    "SD",
    lim=1.5,
    sep=[7, 12],
)
a = p.panel("E", (128, 90, 55, 96), "Collagen minus C1q", (3, 18, 5, 19))
b = s1.query('measure=="Collagen minus C1q"').set_index("study").loc[studies]
forest(a, b, [""] * len(b), [colors[k] for k in b.tissue], "Gap (SD)")
a.set_ylim(14.5, -0.5)
for yy in (6.5, 11.5):
    a.axhline(yy, color="#c1cede", lw=0.7)
a = p.panel("F", (0, 186, 63, 60), "Treatment vs placebo", (20, 10, 5, 12))
z = (
    data("matrix_summary")
    .query('arm=="Between arms" and tissue=="All"')
    .set_index("measure")
    .loc[
        [
            "Complement",
            "Collagen",
            "Collagen minus C1q",
            "Junctions minus C1q",
            "Collagen minus Myeloid",
        ]
    ]
)
forest(
    a,
    z,
    ["C1q", "Collagen", "Col. − C1q", "J − C1q", "Col. − My."],
    [TEAL, BLUE, PURPLE, RED, GOLD],
    "Difference (SD)",
)
a = p.panel("G", (63, 186, 60, 60), "Clinical activity", (21, 10, 3, 12))
z = (
    data("clinical_pool")
    .query('tissue=="All"')
    .set_index("score")
    .loc[["CXCL9/10", "Interferon", "Myeloid", "Vascular vs adhesion", "Adhesion", "Junctions"]]
)
forest(
    a,
    z,
    ["CXCL9/10", "IFN", "Myeloid", "J − A", "Adhesion", "Junctions"],
    [RED, PURPLE, TEAL, BLUE, BLUE, BLUE],
    "Spearman r",
)
a = p.panel("H", (123, 186, 60, 60), "CXCL9/10 and activity", (20, 10, 3, 12))
z = (
    data("clinical")
    .query('family=="Activity" and score=="CXCL9/10"')
    .set_index("study")
    .reindex(studies)
    .dropna()
)
forest(a, z, [i[3:] for i in z.index], [colors[k] for k in z.tissue], "Spearman r")
done(p)
