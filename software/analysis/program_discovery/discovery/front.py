from drawlib import *

pr = read(audit / "projects.tsv")
sm = read(audit / "summary.tsv")
sc = df(audit / "sc.tsv")
de = df("de.tsv")
reg = sm.iloc[:, 0].tolist()
labels = [
    "sc/snRNA",
    "Bulk RNA",
    "Arrays",
    "Small RNA",
    "Other RNA",
    "Targeted",
    "Spatial",
    "Spatial",
    "Spatial",
    "Protein",
    "Protein",
    "Cytometry",
    "Cytometry",
    "Cytometry",
    "Receptors",
    "DNAme",
    "Chromatin",
    "Chromatin",
    "GWAS",
    "QTL",
    "QTL",
    "Metabolites",
    "Metabolites",
    "Microbiota",
    "Microbiota",
]
assert len(labels) == len(reg)
pr["group"] = pr.iloc[:, 1].map(dict(zip(reg, labels)))
pr["sys"] = pr.iloc[:, 2].str.split(" / ")
r = pr.explode("sys")
r["sys"] = r.sys.str[:2]
M = (
    r.groupby(["sys", "group"])["一期来源组"]
    .nunique()
    .unstack()
    .reindex(columns=list(dict.fromkeys(labels)))
    .reindex([str(i).zfill(2) for i in range(1, 10)])
)
M.index = [
    "Rheumatic",
    "Digestive",
    "Respiratory",
    "Nervous",
    "Cardiometabolic",
    "Skin",
    "Urogenital",
    "Oral",
    "Systemic",
]
M.to_csv("viz/coverage.tsv", sep="\t")
q = df("viz/counts.tsv")


def f1():
    p = Page("F1", 239)
    a = p.panel("A", (0, 0, 114, 68), "Source groups by assay", (26, 10, 2, 23))
    dots(a, np.log10(M + 1), np.sqrt(np.log10(M.values + 1) / 2.9), seq, (0, 2.65), 69)
    key(p, (78, 2.3, 26, 1.9), seq, [0, 2.65], [0.30, 1, 2.6], ["1", "10", "400"])
    a = p.panel("B", (114, 0, 69, 68), "Named profiles (millions)", (24, 10, 3, 4))
    t = df("viz/global.tsv").head(11)
    ns = t.label.replace(
        {
            "MonoMac": "MonoMac",
            "Oligodendrocyte": "Oligodend.",
            "Epithelial": "Epithelium",
            "Endothelial": "Endothelium",
        }
    )
    hbar(a, ns, t.n.values / 1e6, colors=[LINE[k] for k in t.label], ext=1.24)
    a = p.panel("C", (0, 68, 96, 99), "Integrated atlas   23,031,807 profiles", (3, 8, 3, 1))
    emb(
        a,
        "global",
        [
            ("T cells", 11, 58),
            ("NK", 10, 36),
            ("B cells", 30, 30),
            ("Monocytes / macrophages", 49, 9),
            ("Neurons", 90, 42),
            ("Plasma", 37, 58),
            ("Fibroblasts", 81, 61),
            ("Epithelium", 50, 86),
            ("Microglia", 78, 11),
            ("DC", 43, 23),
            ("Mast", 39, 43),
            ("Endothelium", 57, 49),
            ("Oligodend.", 72, 30),
            ("Mural", 65, 64),
            ("OPC", 94, 17),
            ("Astrocytes", 74, 37),
            ("Neutrophils", 55, 34),
        ],
    )
    for lt, x, y, k, title, lbs in [
        ("D", 96, 68, "cell", "Single cells", []),
        ("E", 139.5, 68, "nucleus", "Nuclei", []),
        (
            "F",
            96,
            117.5,
            "MonoMac",
            "Myeloid subsets",
            [
                ("VCAN", 20, 62),
                ("CDKN1C", 22, 18),
                ("C1QA", 44, 72),
                ("FABP4", 81, 82),
                ("FOLR2", 69, 40),
            ],
        ),
        (
            "G",
            139.5,
            117.5,
            "T",
            "T cell subsets",
            [
                ("CCR7", 16, 50),
                ("CCR6", 50, 37),
                ("GZMK", 68, 21),
                ("FGFBP2", 82, 9),
                ("LEF1", 34, 91),
            ],
        ),
    ]:
        a = p.panel(lt, (x, y, 43.5, 49.5), title, (1.5, 8, 1.5, 1))
        emb(a, k, lbs)
    a = p.panel("H", (0, 168, 91, 71), "Lineage markers", (22, 10, 2, 18))
    m = (
        df("viz/markers.tsv")
        .groupby(["cluster", "gene"])[["mean", "fraction"]]
        .mean()
        .reset_index()
    )
    order = "T B NK MonoMac Epithelial Fibroblast Endothelial Neuron Astrocyte Oligodendrocyte Microglia".split()
    genes = "CD3D MS4A1 NKG7 LST1 EPCAM COL1A1 VWF SNAP25 GFAP MBP P2RY12".split()
    U = m.pivot(index="cluster", columns="gene", values="mean").reindex(index=order, columns=genes)
    Z = U.apply(zscore, nan_policy="omit")
    Z.index = [
        "T",
        "B",
        "NK",
        "MonoMac",
        "Epithelial",
        "Fibroblast",
        "Endothelial",
        "Neuron",
        "Astrocyte",
        "Oligodend.",
        "Microglia",
    ]
    dots(
        a,
        Z,
        m.pivot(index="cluster", columns="gene", values="fraction")
        .reindex(index=order, columns=genes)
        .values,
        cmap,
        (-2.5, 2.5),
        88,
    )
    key(p, (54, 170, 26, 1.9), cmap, [-2.5, 2.5], [-2, 0, 2])
    a = p.panel("I", (92, 168, 91, 71), "Donors in the smaller group", (23, 10, 3, 19))
    gs = [
        "T",
        "B",
        "NK",
        "MonoMac",
        "Epithelial",
        "Fibroblast",
        "Endothelial",
        "Microglia",
        "Astrocyte",
        "Neuron",
    ]
    dd = de.copy()
    dd["min"] = dd[["case", "ref"]].min(1)
    V = (
        dd[dd.cluster.isin(gs)]
        .pivot(index=["p", "dx"], columns="cluster", values="min")
        .reindex(columns=gs)
    )
    ix = [
        ("218acb_blood", "01.02"),
        ("d18736_blood", "01.01"),
        ("cdabcf_blood", "09.01"),
        ("0e5c75_ileum", "02.01"),
        ("9fcb0b_gingiva", "08.01"),
        ("b0ef44_skin", "06.02"),
        ("df1edb_labial_gland", "01.04"),
        ("9f2226_lung", "03.04"),
        ("37a17b_cortex", "04.03"),
        ("37a17b_cortex", "04.04"),
    ]
    V = V.reindex(index=pd.MultiIndex.from_tuples(ix))
    V.index = [
        "SLE blood",
        "RA blood",
        "Sepsis",
        "CD ileum",
        "Gingiva",
        "Skin",
        "Labial gland",
        "CF lung",
        "AD cortex",
        "PD cortex",
    ]
    V.columns = [
        "T",
        "B",
        "NK",
        "MonoMac",
        "Epithelial",
        "Fibroblast",
        "Endothelial",
        "Microglia",
        "Astrocyte",
        "Neuron",
    ]
    V.to_csv("viz/arms.tsv", sep="\t")
    grid(a, V, [0, 110], seq, True, 53)
    key(p, (159, 170, 19, 1.9), seq, [0, 110], [0, 105], ["0", "100+"])
    details(
        p,
        [
            (
                "Registry",
                "viz/coverage.tsv",
                "Distinct registry source groups by organ system and assay family. Area and color encode log counts. A source can contribute to multiple systems. This panel describes registration, not model eligibility.",
            ),
            (
                "reference atlas",
                "viz/global.tsv",
                "Eleven most abundant of 33 lineages. MonoMac includes monocytes and macrophages. Counts are in millions.",
            ),
            (
                "reference atlas",
                "viz/global.tsv",
                "Global UMAP of all 23,031,807 named profiles. A smoothed pixel is the abundance-weighted mixture of lineage colors. Selected labels identify density peaks.",
            ),
            (
                "reference atlas",
                "viz/cell.tsv",
                "Single-cell density for 18,770,949 profiles in the same coordinate system as C.",
            ),
            (
                "reference atlas",
                "viz/nucleus.tsv",
                "Nuclear density for 4,260,858 profiles in the same coordinate system as C.",
            ),
            (
                "reference atlas",
                "viz/MonoMac.tsv",
                "Within-lineage embedding of all named monocyte and macrophage clusters. Labels mark selected dominant clusters by marker.",
            ),
            (
                "reference atlas",
                "viz/T.tsv",
                "Within-lineage embedding of named T cell clusters. The two cytotoxic and effector memory clusters are T.07 and T.05.",
            ),
            (
                "Count matrices",
                "viz/markers.tsv",
                "Mean donor log2(1 + CPM), standardized across lineages within marker. Area denotes the fraction of donor aggregates with nonzero counts. Each project and tissue stratum with at least five eligible donors has equal weight.",
            ),
            (
                "Donor models",
                "viz/arms.tsv",
                "Numbers of donors in the smaller arm of selected models with at least 20 profiles and 10,000 mapped counts per donor. Empty positions did not meet the model criteria. The RA row uses d18736. AD and PD share reference donors.",
            ),
        ],
    )


if __name__ == "__main__":
    f1()
