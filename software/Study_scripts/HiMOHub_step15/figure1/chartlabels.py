from himofig import *
from cellmap import stroke, frame


def mainmap(p, box, repo):
    a = p.panel("C", box, "Integrated atlas (23,031,807 profiles)", pad=(0, 6, 0, 0))
    W = box[2]
    H = box[3] - 6
    T = pd.read_table(repo / "Atlas_global_lineages.tsv").set_index("lineage")
    d = pd.read_table(repo / "global.tsv.gz", usecols=["x", "y", "lineage", "n"])
    assert len(T) == 33 and d.n.sum() == 23031807 and T.color.to_dict() == LINE
    an, _, _ = frame(a, d, T, "lineage", "profiles", W, H)
    names = {
        "NK": "NK cells",
        "Plasma": "Plasma cells",
        "ILC": "ILCs",
        "DC": "DCs",
        "HSPC": "HSPCs",
        "Platelet": "Platelets / MKs",
        "OPC": "OPCs",
        "Glia": "Other glia",
        "MonoMac": "Monocytes and\nmacrophages",
    }
    loc = {
        "T": (19, 34.5),
        "MonoMac": (33.0, 4.5),
        "B": (24.5, 14.2),
        "NK": (12.1, 18.2),
        "ILC": (17, 26.9),
        "HSPC": (25, 23),
        "Plasma": (26.2, 39.2),
        "Erythroid": (28, 44.0),
        "Epithelial": (46, 52),
        "DC": (41, 10.6),
        "Microglia": (67.5, 4.1),
        "OPC": (89.5, 8.1),
        "Platelet": (30, 18.5),
        "Basophil": (38, 26.1),
        "Eosinophil": (50.8, 18.2),
        "Mast": (37.7, 31.4),
        "Neutrophil": (63.5, 22.0),
        "Oligodendrocyte": (62.1, 11.9),
        "Hepatocyte": (92.1, 13.5),
        "Cholangiocyte": (92.7, 18.4),
        "Astrocyte": (75, 25.7),
        "Neuron": (93.7, 23),
        "Endothelial": (45.8, 35.9),
        "Adipocyte": (53.8, 29.8),
        "Mural": (53.6, 40.6),
        "Chondrocyte": (92.5, 36.3),
        "Mesothelial": (76, 30.7),
        "Stellate": (94, 27.7),
        "Odontoblast": (91.8, 42.4),
        "Fibroblast": (92, 39.6),
        "Melanocyte": (74.2, 53.3),
        "Glia": (92, 47.5),
        "Cardiomyocyte": (91, 57.1),
    }
    loc.update(
        {
            "Odontoblast": (92, 44.0),
            "Stellate": (93.9, 31.4),
            "Mesothelial": (73.5, 34.1),
            "Adipocyte": (52.9, 26.5),
            "Eosinophil": (50, 14.6),
            "HSPC": (23.5, 26.5),
            "ILC": (11.4, 26.6),
            "Basophil": (33.6, 22.7),
            "Mast": (34.6, 30.5),
            "Astrocyte": (74.0, 26.2),
            "Oligodendrocyte": (60.6, 9.6),
        }
    )
    loc.update(
        {
            "NK": (11.0, 14.5),
            "B": (26.3, 11.3),
            "DC": (41.1, 7.9),
            "Platelet": (32.2, 16.4),
            "Eosinophil": (51.0, 13.9),
            "Neutrophil": (60.0, 19.1),
            "Basophil": (32.8, 20.9),
            "HSPC": (26, 24.7),
            "ILC": (15.5, 29.0),
            "Mast": (36.6, 28.85),
            "Microglia": (73.0, 4.5),
            "Oligodendrocyte": (54.5, 9.1),
            "Endothelial": (47.8, 36.7),
            "Adipocyte": (57, 24.3),
            "Mesothelial": (68.2, 34.8),
            "Mural": (54.0, 41.0),
            "Stellate": (93.3, 30.2),
            "Chondrocyte": (93.3, 35.1),
            "Astrocyte": (72.8, 21.6),
            "Cholangiocyte": (92.5, 17.1),
            "Cardiomyocyte": (91.7, 56.5),
            "Plasma": (30.0, 38.0),
            "Erythroid": (27, 43),
            "Fibroblast": (91, 39.6),
            "Odontoblast": (92.7, 44.1),
            "Melanocyte": (69.4, 53.0),
        }
    )
    loc.update(
        {
            "NK": (10, 19),
            "B": (14, 12.5),
            "DC": (31, 9),
            "Platelet": (32, 14.9),
            "Basophil": (31.0, 21.9),
            "HSPC": (24.0, 25.8),
            "ILC": (15, 29.5),
            "Eosinophil": (45.8, 18.8),
            "Neutrophil": (61.2, 14.2),
            "Plasma": (26.4, 37.6),
            "Endothelial": (46.2, 33.5),
            "Mesothelial": (70.5, 36.1),
            "Mast": (35.4, 29.9),
            "Mural": (53.6, 39.8),
            "Astrocyte": (67.4, 28.0),
            "Chondrocyte": (93.3, 34.3),
            "Adipocyte": (54.0, 25),
            "Oligodendrocyte": (54, 7.7),
        }
    )
    loc.update(
        {
            "MonoMac": (28, 4),
            "B": (26, 11.5),
            "DC": (39, 8.6),
            "NK": (11, 18.4),
            "Platelet": (32, 15.7),
            "Oligodendrocyte": (53, 8.0),
            "Microglia": (72, 3.8),
            "Neutrophil": (55, 13.5),
            "Eosinophil": (43, 19.4),
            "HSPC": (23, 25.6),
            "Basophil": (31.4, 22.0),
            "Astrocyte": (75.9, 24.9),
            "Cholangiocyte": (92.6, 18.3),
            "Adipocyte": (55.1, 26),
            "Endothelial": (47.9, 33.0),
            "Plasma": (26, 37.3),
            "Hepatocyte": (91.9, 13.4),
            "Mast": (35.3, 29.5),
        }
    )
    loc.update(
        {
            "DC": (35.8, 9.3),
            "B": (27, 12.1),
            "Platelet": (16, 15.8),
            "NK": (10.3, 20.5),
            "Eosinophil": (48.3, 17.7),
            "Neutrophil": (54.8, 13.2),
            "Oligodendrocyte": (55.5, 7.8),
            "Astrocyte": (70.0, 21.5),
            "Neuron": (92, 25.6),
            "Basophil": (29, 22.2),
        }
    )
    for (k, r), s in zip(T.iterrows(), an):
        x, y = loc[k]
        stroke(a, x, y, s, names.get(k, r.label))
    x, y = 6, H - 6
    for dx, dy in [(10, 0), (0, -10)]:
        a.annotate(
            "",
            xy=(x + dx, y + dy),
            xytext=(x, y),
            arrowprops=dict(
                arrowstyle="-|>", lw=0.8, color="black", shrinkA=0, shrinkB=0, mutation_scale=7
            ),
        )
    a.text(x + 5, y + 2.8, "UMAP 1", ha="center", va="center")
    a.text(x - 2.7, y - 5, "UMAP 2", ha="center", va="center", rotation=90)


def label_positions(g, order):
    # Representative mode for each printed phenotype, coordinates in mm.
    seats = {
        "T": [
            (8.5, 14.4),
            (9.6, 33.1),
            (12.5, 23.5),
            (28.6, 18.5),
            (52.2, 10.3),
            (47.0, 24.4),
            (39.6, 35.2),
            (18.8, 2.2),
            (39.2, 2.4),
            (22.5, 36.6),
            (27.1, 11),
            (49, 18),
            (8.4, 6.8),
        ],
        "MonoMac": [
            (10.2, 31.6),
            (48, 37),
            (51, 23.5),
            (28.9, 38.1),
            (11, 3.2),
            (8.2, 14.7),
            (51.3, 12.5),
            (48.8, 17.4),
            (10.3, 20.8),
            (29.6, 5.0),
            (48.3, 2.2),
            (18.9, 25.1),
        ],
        "Fibroblast": [
            (46.1, 37.4),
            (10.9, 3.1),
            (10.0, 26.5),
            (8.2, 36.2),
            (33.3, 2.6),
            (28.5, 37.6),
            (51.8, 22.7),
            (47.1, 30.5),
            (49.9, 8.5),
            (13, 15.9),
            (31.3, 17.8),
        ],
    }
    if g == "T":
        seats[g][1] = (9.2, 32.3)
        seats[g][9] = (23, 37.8)
        seats[g][6] = (41, 36.6)
        seats[g][5] = (49.0, 28)
        seats[g][11] = (51.0, 15.4)
        seats[g][2] = (11.8, 22.5)
        seats[g][3] = (28, 17.7)
    if g == "MonoMac":
        seats[g][0] = (9.0, 31.6)
        seats[g][3] = (27.0, 30.9)
        seats[g][11] = (27.8, 37)
    if g == "T":
        seats[g][1] = (9.9, 31.7)
        seats[g][9] = (20.5, 35.8)
        seats[g][5] = (43.9, 22.8)
        seats[g][11] = (51.8, 28.8)
        seats[g].insert(3, (30.8, 38.2))
    return np.array(seats[g])
