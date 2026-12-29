from art import *

p = Page("S70", 242)
a = p.panel("A", (0, 0, 90, 81), "Sources of intestinal RNA", (18, 17, 5, 20))
g = ["PECAM1", "CLDN5", "CDH5", "ESAM", "JAM2", "SELE", "SELP", "ICAM1", "VCAM1", "CXCL9", "CXCL10"]
mat(
    p,
    a,
    data("sources").query('selection=="All"').rename(columns={"mean": "beta"}),
    "gene",
    "lineage",
    g,
    ["Endothelial", "Fibroblast", "Epithelial", "MonoMac", "T", "Other"],
    g,
    ["Endothelial", "Fibroblast", "Epithelial", "Myeloid", "T cells", "Other"],
    (42, 7, 34, 2.6),
    "Share (%)",
    lim=(0, 100),
    sep=[5, 9],
    dot=False,
)
a = p.panel("B", (90, 0, 93, 81), "Endothelial RNA at resolving sites", (26, 15, 5, 14))
programs = [
    "Junctions",
    "Adhesion",
    "Rolling",
    "Arrest",
    "CXCL9/10",
    "Endothelium",
    "Junctions vs adhesion",
    "Adhesion vs EC",
]
v = ["Junctions", "Adhesion", "Selectins", "ICAM/VCAM", "CXCL9/10", "EC genes", "J − A", "A − EC"]
z = data("cell_changes").query('history=="IN" and category=="RNA"').set_index("measure")
bysite(
    a,
    v,
    [(s, z.reindex([s + " | " + t for t in programs])) for s in ["All EC", "CA4"]],
    1.0,
    [BLUE, PURPLE],
    "Change in log2(1 + CPM)",
)
a = p.panel("C", (0, 81, 100, 67), "Changes in immune cell fractions", (24, 17, 6, 18))
z = data("cell_pair").query('history=="All" and subset=="All EC"')
mat(
    p,
    a,
    z,
    "program",
    "measure",
    programs,
    ["Myeloid", "IL1B", "C1Q", "Plasma", "IgG", "T cells", "Treg", "CCR6"],
    v,
    ["Myeloid", "IL1B", "C1Q", "Plasma", "IgG", "T cells", "Treg", "CCR6"],
    (34, 88, 30, 2.4),
    "r",
    sep=[5, 6],
)
p.fig.text(0.414, 0.628, "• q < 0.05", ha="left")
a = p.panel("D", (100, 81, 83, 67), "CA4 and heavy chain usage", (18, 15, 7, 14))
z = (
    data("atlas_local")
    .query('model=="Paired" and subset=="CA4" and program=="Adhesion" and measure=="Heavy IgG"')
    .iloc[0]
)
scatter(
    a,
    pd.read_pickle(Q / "links.pkl")["CA4", "Adhesion", "Heavy IgG"],
    PURPLE,
    "CA4 adhesion change",
    "IgG change (pp)",
    z.q,
)
a = p.panel("E", (0, 148, 84, 94), "ICAM/VCAM and IL1B monocytes", (32, 8, 6, 12))
z = (
    data("atlas_studies")
    .query(
        "tech=='cell' and model=='Group-adjusted' and subset=='All EC' and measure=='IL1B' and program=='Arrest'"
    )
    .sort_values("project_number")
)
organ = [
    "Lung",
    "Bronchus",
    "Gingiva",
    "Skin",
    "Labial gland",
    "Carotid",
    "Lung",
    "Lung",
    "Ileum",
    "Lung",
    "Skin",
    "Endometrium",
    "Ileum",
    "Colon",
    "Endometrium",
    "Lung",
    "Skin",
    "Skin",
    "Synovium",
    "Skin",
]
assert z.project_number.tolist() == [
    1,
    2,
    6,
    13,
    15,
    35,
    41,
    42,
    44,
    45,
    48,
    49,
    51,
    52,
    64,
    67,
    72,
    74,
    82,
    250,
]
forest(
    a,
    z,
    [k + "  " + str(j) for k, j in zip(organ, z.project_number)],
    [TEAL if j not in [6, 35, 41, 44] else PURPLE for j in z.project_number],
    "Adjusted rank correlation",
)
a.set_xticks([-1, -0.5, 0, 0.5, 1])
a.set_xlim(-1.05, 1.05)
a = p.panel("F", (84, 148, 99, 94), "Cross-sectional associations", (26, 18, 6, 22))
z = data("atlas_summary").query(
    'scope=="All" and tech=="cell" and subset=="All EC" and model=="Group-adjusted"'
)
mat(
    p,
    a,
    z,
    "program",
    "measure",
    ["Junctions", "Adhesion", "Rolling", "Arrest", "CXCL9/10", "Gap"],
    ["Pan-immune", "Myeloid", "IL1B", "Plasma", "IgG", "Treg"],
    v[:5] + ["J − A"],
    ["Leukocytes", "Myeloid", "IL1B", "Plasma", "IgG", "Treg"],
    (119, 155, 31, 2.4),
    "r",
    lim=0.4,
    sep=[5],
)
p.fig.text(0.89, 0.349, "• q < 0.05", ha="center")
done(p)
