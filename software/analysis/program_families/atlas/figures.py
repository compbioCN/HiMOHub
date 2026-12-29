from lib import *
from drawlib import *
from matplotlib.patches import Ellipse, Circle, Polygon, FancyArrowPatch
from matplotlib import colors
from matplotlib.collections import LineCollection
from scipy.stats import gaussian_kde

go = "../../program_discovery/discovery/"


def prior(f):
    return df(prev / f)


def table(f):
    return pd.read_csv(prev / "viz" / (f + ".tsv"), sep="\t", index_col=0)


def emb(a, k, labels=()):
    a.imshow(
        np.load(prev / "viz" / (k + ".npy")),
        extent=(0, 100, 100, 0),
        interpolation="lanczos",
        aspect="auto",
    )
    a.axis("off")
    for t, x, y in labels:
        a.text(x, y, t, ha="center", va="center", color="white", path_effects=W)
        a.text(x, y, t, ha="center", va="center", color="black")


def off(a, w, h):
    a.set(xlim=(0, w), ylim=(h, 0))
    a.axis("off")


def graphic(a):
    off(a, 174, 30)
    rng = np.random.default_rng(33)
    for x, t, k in [
        (13, "Tissue & blood", "260 projects"),
        (48, "Cell and nucleus", "23,031,807 profiles"),
        (84, "Cell identities", "33 classes, 258 clusters"),
        (123, "Donor counts", "15,742,936 profiles"),
        (160, "Program families", "40 source groups"),
    ]:
        a.text(x, 2.65, t, weight="bold", ha="center", va="center", size=10)
        a.text(x, 27, k, ha="center", va="center")
    for x in [30, 65, 103, 142]:
        a.annotate(
            "",
            xy=(x + 3, 14),
            xytext=(x - 3, 14),
            arrowprops=dict(arrowstyle="-|>", lw=1.05, color="#243d59", shrinkA=0, shrinkB=0),
        )
    t = np.linspace(1, 24, 120)
    y = 13 + 1.3 * np.sin(t * 0.45)
    a.fill_between(t, y, 22, color="#F7DBF0")
    for x in np.arange(2, 24, 2.7):
        y = 11 + 1.3 * np.sin(x * 0.45)
        a.add_patch(
            Ellipse((x, y), 2.6, 6, angle=17 * np.cos(x * 0.45), fc="#F1AC8C", ec="#9B584B", lw=0.5)
        )
        a.add_patch(Ellipse((x, y + 1), 1.45, 2.4, fc=PURPLE))
    a.plot(t, 18 + 1 * np.sin(t * 0.3), color="#AF5344", lw=7)
    a.plot(t, 18 + 1 * np.sin(t * 0.3), color="#FAD5C5", lw=5.5)
    for x in range(2, 24, 3):
        a.add_patch(Ellipse((x, 18 + np.sin(x * 0.3)), 2, 0.85, fc=RED, angle=18 * np.cos(x * 0.3)))
    for x in range(2, 24, 4):
        a.add_patch(Circle((x, 15 + 0.8 * rng.normal()), 0.82, fc=BLUE, ec="white", lw=0.4))
    for x, y, r, c in [(43, 13, 6.8, TEAL), (55, 17, 4.2, PURPLE)]:
        a.add_patch(Circle((x, y), r, ec=c, lw=1.4, fc=to_rgba(c, 0.24)))
        a.add_patch(Circle((x, y), 3.6, fc="#C7AED5", ec=PURPLE, lw=0.65))
        for i in range(10):
            b = i * 0.61
            z = 2.45 if i % 2 else 1.6
            a.add_patch(
                Ellipse((x + z * np.cos(b), y + z * np.sin(b)), 1.55, 0.65, angle=i * 42, fc=PURPLE)
            )
        if x < 50:
            for b in np.arange(0, 6, 0.47):
                a.add_patch(
                    Ellipse(
                        (x + 5.2 * np.cos(b), y + 5.2 * np.sin(b)),
                        2,
                        0.8,
                        angle=80 + 57 * b,
                        fc=TEAL,
                    )
                )
    for j, (x, y, c) in enumerate(
        [(76, 11, TEAL), (84, 19, RED), (89, 10, BLUE), (92, 16, GOLD), (77, 18, PURPLE)]
    ):
        A = rng.normal(size=(60, 2)) @ np.array([[1.7, 0.4], [0.2, 1.15]]) + [x, y]
        a.scatter(*A.T, c=c, s=4, edgecolors="none")
    for i, c in enumerate([TEAL, RED, BLUE, GOLD, PURPLE]):
        for j in range(9):
            a.add_patch(
                Rectangle(
                    (111 + j * 2.6, 7 + 3 * i),
                    2.25,
                    2.58,
                    fc=c,
                    alpha=rng.uniform(0.6, 1) if j // 2 == i else rng.uniform(0.09, 0.36),
                )
            )
    X = rng.normal(size=(5, 2)) * [1.15, 1]
    for j, (x, y, c) in enumerate(
        [(153, 11, TEAL), (162, 18, RED), (166, 9.5, BLUE), (151, 19, GOLD)]
    ):
        pts = X * 1.7 + [x, y]
        a.plot(*np.vstack((pts[0], pts[1], pts[3], pts[2], pts[0], pts[4])).T, c=c, lw=0.8)
        a.plot([159, x], [13, y], color="#667D95", lw=0.6, zorder=-1)
        a.scatter(*pts.T, s=[33, 14, 22, 24, 33], color=c, edgecolor="white", linewidth=0.5)
    a.scatter(159, 13, s=48, c=PURPLE, ec="white", lw=0.6)


def front():
    p = Page("F1", 247)
    a = p.panel("A", (0, 0, 183, 31), "", (7, 0, 2, 1))
    graphic(a)
    a = p.panel("B", (0, 31, 183, 65), "Study coverage by assay", (27, 10, 3, 19))
    M = table("coverage")
    grid(
        a,
        np.log10(M + 1),
        [0, 2.62],
        Cmap.from_list("Light", ["#FCF6EA", "#F5BC6E", "#E67563"]),
        False,
        44,
    )
    for i, j in zip(*np.where(M.notna())):
        a.text(j + 0.5, i + 0.5, str(int(M.iloc[i, j])), ha="center", va="center")
    a.set_xticklabels(
        [
            "sc/snRNA",
            "Bulk RNA",
            "Arrays",
            "Small RNA",
            "Other RNA",
            "Targeted",
            "Spatial",
            "Protein",
            "Cytometry",
            "Receptors",
            "DNAme",
            "Chromatin",
            "GWAS",
            "QTL",
            "Metabolites",
            "Microbiota",
        ],
        rotation=42,
        ha="right",
        rotation_mode="anchor",
    )
    a = p.panel("C", (0, 96, 183, 89), "Integrated atlas", (2, 8, 101, 1))
    emb(
        a,
        "global",
        [
            ("T cells", 11, 58),
            ("NK", 10, 36),
            ("B cells", 30, 30),
            ("Monocytes / macrophages", 45, 9),
            ("Neurons", 90, 44),
            ("Plasma", 37, 58),
            ("Fibroblasts", 81, 61),
            ("Epithelium", 50, 86),
            ("Microglia", 79, 10),
            ("DC", 43, 23),
            ("Mast", 39, 43),
            ("Endothelium", 57, 49),
            ("Oligodend.", 72, 28),
            ("Mural", 65, 67),
            ("OPC", 94, 17),
            ("Astrocytes", 76, 37),
            ("Neutrophils", 53, 33),
        ],
    )
    for i, (k, t, lbs) in enumerate(
        [
            ("cell", "Single cells", []),
            ("nucleus", "Nuclei", []),
            ("Microglia", "Microglia", [("P2RY12", 32, 15), ("HLA-DPA1", 65, 84)]),
            (
                "MonoMac",
                "Myeloid",
                [("VCAN", 24, 59), ("CDKN1C", 28, 17), ("C1QA", 44, 74), ("FABP4", 80, 85)],
            ),
            (
                "T",
                "T cells",
                [("CCR7", 21, 51), ("CCR6", 50, 36), ("GZMK", 69, 18), ("LEF1", 35, 88)],
            ),
            (
                "Epithelial",
                "Epithelial",
                [("MUC2", 62, 16), ("SFTPC", 24, 31), ("KRT6A", 28, 67), ("KCNJ1", 76, 80)],
            ),
        ]
    ):
        a = p.sub((82 + 33.6 * (i % 3), 104 + 44 * (i // 3), 32.7, 33.8))
        emb(a, k, lbs)
        a.set_title(t)
    a = p.panel("D", (0, 185, 89, 62), "Lineage markers", (20, 10, 1, 17))
    m = (
        prior("viz/markers.tsv")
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
        61,
    )
    key(p, (58, 186.7, 24, 1.9), cmap, [-2.5, 2.5], [-2, 0, 2])
    a = p.panel("E", (89, 185, 94, 62), "Smaller donor group", (23, 10, 3, 18))
    V = table("arms")
    grid(a, V, [0, 110], seq, True, 52)
    key(p, (156, 186.7, 19, 1.9), seq, [0, 110], [0, 105], ["0", "100+"])
    details(
        p,
        [
            (
                "Analysis population",
                "cells/index.tsv",
                "Study design. The 260 projects yield 23,031,807 named profiles in 33 classes and 258 numbered clusters. Of these, 15,742,936 profiles have donor codes and counts. Forty source groups contribute to local NMF models. Illustrations show the analysis steps.",
            ),
            (
                "Registry",
                go + "viz/coverage.tsv",
                "Distinct registered source groups per organ system and assay family. Shading follows log10(1 + count). Blank cells indicate no registered source. A group may occur in several systems or assays.",
            ),
            (
                "Selected atlas",
                go + "viz/global.tsv",
                "All 23,031,807 profiles with named clusters contribute to the integrated UMAP. Cells (18,770,949) and nuclei (4,260,858) share the global coordinates. Four lineage views use within-lineage coordinates and are colored by cluster. Marker labels identify selected clusters. Pixel hues mix lineage or cluster colors by local density.",
            ),
            (
                "Donor pseudobulk",
                go + "viz/markers.tsv",
                "Mean log2(1 + CPM) standardized within gene. Area gives the fraction of nonzero donor aggregates. Strata with at least five eligible donors receive equal weight.",
            ),
            (
                "Donor contrasts",
                go + "viz/arms.tsv",
                "Donor counts in the smaller arm of selected models, requiring 20 profiles and 10,000 mapped counts per donor. Blank cells lack an eligible comparison. The RA series is d18736. The AD and PD comparisons share references.",
            ),
        ],
    )


if __name__ == "__main__":
    front()
