"""Plot all named reference atlas grid entries with direct phenotype labels at in-panel scale."""

from pathlib import Path
import sys

here = Path(__file__).resolve().parent
prev = here.parents[1] / "multiomics"
sys.path.insert(0, str(prev / "overview"))
sys.path.insert(0, str(prev))
from cellmap import image, frame, place, short, dim, stroke
from himofig import *
from matplotlib.colors import to_rgb
from matplotlib import patheffects as pe

repo = ROOT / "reference_atlas/report"
newnames = {
    "T": [
        "Naive-like",
        "Memory CD4",
        "CD8 effector memory",
        "Treg",
        "Cytotoxic",
        "Cycling",
        "IFN-high",
        "MAIT-like",
        "γδ T",
    ],
    "MonoMac": [
        "Classical",
        "Nonclassical",
        "IFN-high",
        "Inflammatory",
        "Alveolar",
        "Perivascular",
        "C1q-rich",
        "Cycling",
    ],
    "Epithelial": [],
    "Fibroblast": [],
}
tags = {
    "T": "T cells",
    "MonoMac": "Monocytes and macrophages",
    "Epithelial": "Epithelial cells",
    "Fibroblast": "Fibroblasts",
}


# Each entry has the original unabridged reference atlas annotation in map_labels.tsv.
def combine(key, g):
    marker, rest = short(key).split("+\n")
    if g == "Epithelial":
        names = {
            "MUC2": "Intestinal goblet",
            "MUC5AC": "MUC5AC+ goblet",
            "KRT6A": "Reactive",
            "KRT16": "Reactive",
            "MX1": "IFN-high",
            "PAEP": "Endometrial",
            "SCGB2A1": "Endometrial",
            "MKI67": "Cycling",
        }
        return names.get(marker, rest[0].upper() + rest[1:])
    if g == "T":
        return {
            "CCR7": "CCR7+ naive-like",
            "LEF1": "LEF1",
            "LTB": "LTB+ memory CD4",
            "CCR6": "CCR6+ memory CD4",
            "GZMK": "GZMK+ CD8 TEM",
            "TRDC": "γδ T",
            "SLC4A10": "MAIT-like",
            "ZBTB16": "MAIT-like",
            "FOXP3": "FOXP3+ Treg",
            "IL2RA": "IL2RA+ Treg",
            "MKI67": "Cycling CD8",
            "GZMH": "GZMH+ cytotoxic",
            "FGFBP2": "FGFBP2+ CD8",
            "IFIT1": "IFN-high",
        }[marker]
    if g == "MonoMac":
        return {
            "VCAN": "VCAN+ classical",
            "FCN1": "FCN1+ classical",
            "CDKN1C": "Nonclassical",
            "IFIT1": "IFN-high",
            "CXCL8": "CXCL8+ mono",
            "IL1B": "IL1B+ mono",
            "C1QA": "C1q-rich Mφ",
            "FOLR2": "FOLR2+ Mφ",
            "LYVE1": "LYVE1+ Mφ",
            "FABP4": "FABP4+ Mφ",
            "PPARG": "PPARG+ Mφ",
            "TOP2A": "Cycling Mφ",
        }[marker]
    if g == "Fibroblast":
        return {
            "IL6": "IL6+ inflammatory",
            "CXCL1": "CXCL1+ inflam.",
            "LEFTY2": "Decidual-like",
            "IGFBP1": "Decidual-like",
            "PI16": "PI16+ adventitial",
            "DPT": "DPT+ adventitial",
            "WNT2B": "Intestinal niche",
            "TOP2A": "Cycling",
            "HLA-DRA": "MHC II-high",
            "PRG4": "Synovial lining",
            "NPNT": "Alveolar",
            "TAGLN": "Myofibroblasts",
            "ACTA2": "Myofibroblasts",
        }[marker]


def compact(key, g):
    label = combine(key, g)
    if g == "Epithelial":
        return {
            "Endometrial": "Endometrial\nsecretory",
            "Intestinal goblet": "MUC2+\ngoblet",
            "MUC5AC+ goblet": "MUC5AC+\ngoblet",
            "Spinous": "Spinous",
            "Squamous": "Squamous",
            "Sweat gland": "Sweat gland",
        }.get(label, label)
    if g == "T":
        return {
            "CCR7+ naive-like": "CCR7+\nnaive-like",
            "LEF1+ naive-like": "LEF1+\nnaive-like",
            "LTB+ memory CD4": "LTB+\nmemory CD4",
            "CCR6+ memory CD4": "CCR6+\nmemory CD4",
            "GZMH+ cytotoxic": "GZMH+\ncytotoxic",
            "FGFBP2+ CD8": "FGFBP2+\nCD8",
            "GZMK+ CD8 TEM": "GZMK+\nCD8 TEM",
            "IL2RA+ Treg": "IL2RA+\nTreg",
            "FOXP3+ Treg": "FOXP3+\nTreg",
        }.get(label, label)
    if g == "MonoMac":
        return {
            "FCN1+ classical": "FCN1+\nclassical",
            "VCAN+ classical": "VCAN+\nclassical",
            "CXCL8+ mono": "CXCL8+\nmono",
            "Nonclassical": "Nonclassical",
        }.get(label, label)
    if g == "Fibroblast":
        return {
            "IL6+ inflammatory": "IL6+\ninflam.",
            "CXCL1+ inflam.": "CXCL1+\ninflam.",
            "PI16+ adventitial": "PI16+\nadventitial",
            "DPT+ adventitial": "DPT+\nadventitial",
            "Intestinal niche": "Intestinal\nniche",
            "Synovial lining": "Synovial\nlining",
            "Myofibroblasts": "Myofibroblasts",
        }.get(label, label)


def localmaps(p, x0, y0, W, H, save=False):
    # all points are represented by weighted pixels, no cluster subsetting within the four lineages
    from chartlabels import mainmap, label_positions

    ytop = 66
    wleft = 105
    mainmap(p, (x0, y0, wleft, ytop), repo)
    p.rects["C"] = (x0, y0, W, H)
    p.titles["C"] = "Integrated atlas with within-lineage subtypes"
    d = pd.read_table(repo / "within.tsv.gz", usecols=["x", "y", "cluster", "lineage", "n"])
    assert d.n.sum() == 23031807
    key = pd.read_table(repo / "Atlas_subtypes_named_key.tsv").set_index("cluster")
    results = []
    for i, g in enumerate(["Epithelial", "T", "MonoMac", "Fibroblast"]):
        if i == 0:
            x, y, w, h = wleft, 0, W - wleft, ytop
        else:
            x, y, w, h = (i - 1) * W / 3, ytop, W / 3, H - ytop
        s = d.loc[d.lineage == g].copy()
        tab = key.loc[key.lineage == g].copy()
        tab["label"] = tab.name.map(lambda z: compact(z, g))
        if g == "T":
            tab.loc["T.03", "label"] = "LEF1+ T.03"
            tab.loc["T.06", "label"] = "T.06"
        order = tab.label.drop_duplicates().tolist()
        # Colours and cluster membership follow S1. Repeated labels point to the most abundant component.
        n = s.n.sum()
        p.fig.text(
            (x + x0 + w * 0.5) / p.w,
            1 - (y + y0 + 3.2) / p.h,
            tags[g],
            size=10,
            weight="bold",
            ha="center",
            va="center",
        )
        a = p.sub((x + x0, y + y0 + 5, w, h - 5))
        anchors, im, t = frame(a, s, tab, "cluster", "count", w, h - 5)
        sel = np.array([np.where(tab.label == lab)[0][0] for lab in order])
        av = anchors[sel]
        pos = place(av, order, im, t, w, h - 5) if g == "Epithelial" else label_positions(g, order)
        for label, (u, v), anchor in zip(order, pos, av):
            stroke(a, u, v, anchor, label)
        for j, (id, row) in enumerate(tab.iterrows()):
            label = row.label
            results.append(
                [
                    g,
                    id,
                    row["name"],
                    row.color,
                    row["count"],
                    label.replace("\n", " "),
                    j in sel,
                    *anchors[j],
                    *pos[order.index(label)],
                ]
            )
    pd.DataFrame(
        results,
        columns="lineage cluster full_label color profiles printed anchor anchor_x anchor_y x y".split(),
    ).to_csv(here / "map_labels.tsv", sep="\t", index=False)


if __name__ == "__main__":
    p = Page("F1", 112)
    localmaps(p, 0, 0, 183, 112)
    p.fig.savefig("testC.png", dpi=170)
