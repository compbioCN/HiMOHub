"""Named local maps with exact profile denominators."""

from himofig import *
from pathlib import Path

here = Path(__file__).resolve().parent
sys.path.append(str(ROOT / "multiomics/overview"))
sys.path.append(str(ROOT / "differential_expression/figure1"))
from cellmap import frame, stroke, dim
from chartlabels import mainmap, label_positions
from newmap import compact, tags
from matplotlib.offsetbox import TextArea, HPacker, AnchoredOffsetbox

repo = ROOT / "reference_atlas/report"


def localmaps(p, y0, H):
    W = 183
    ytop = 66
    wleft = 105
    mainmap(p, (0, y0, wleft, ytop), repo)
    p.rects["C"] = (0, y0, W, H)
    p.titles["C"] = "Integrated atlas with within-lineage subtypes"
    d = pd.read_table(repo / "within.tsv.gz", usecols=["x", "y", "cluster", "lineage", "n"])
    assert d.n.sum() == 23031807
    key = pd.read_table(repo / "Atlas_subtypes_named_key.tsv").set_index("cluster")
    old = pd.read_table(ROOT / "differential_expression/figure1/map_labels.tsv")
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
            tab.loc["T.03", "label"] = "LEF1+"
            tab.loc["T.06", "label"] = "LEF1 / CCL5"
        order = tab.label.drop_duplicates().tolist()
        n = s.n.sum()
        title = "Mono. and Mφ" if g == "MonoMac" else tags[g]
        if g == "MonoMac":
            title = "Monocytes / Mφ"
        label = title + f" (n = {n:,})"
        p.fig.text(
            (x + w * 0.5) / p.w,
            1 - (y + y0 + 3.2) / p.h,
            label,
            size=10,
            weight="bold",
            ha="center",
            va="center",
        )
        a = p.sub((x, y + y0 + 5, w, h - 5))
        anchors, im, t = frame(a, s, tab, "cluster", "count", w, h - 5)
        sel = np.array([np.where(tab.label == lab)[0][0] for lab in order])
        av = anchors[sel]
        pos = old.loc[(old.lineage == g) & old.anchor, ["x", "y"]].values.copy()
        assert len(pos) == len(av)
        if g == "T":
            pos[3] = [26.4, 39.0]
            pos[1] = [8.4, 31.6]
            pos[7] = [43.6, 35.9]
            pos[10] = [17.1, 35.2]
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
        columns="lineage cluster source_label color profiles printed anchor anchor_x anchor_y x y".split(),
    ).to_csv(here / "map_labels.tsv", sep="\t", index=False)
