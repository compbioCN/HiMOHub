from plot3 import *
from atlas import names, book, cat
from scipy.cluster.hierarchy import linkage, leaves_list


def build76():
    p = Page("S76", 244)
    m = tab("atlas").query('modality=="cell"')
    tissue = ["Skin", "Gingiva", "Nose", "Lung", "Colon", "Ileum", "Synovium", "Blood"]
    labels = ["Skin", "Gingiva", "Nose", "Lung", "Colon", "Ileum", "Joint", "Blood"]
    u = m.groupby(["program", "tissue", "lineage"]).share.sum().unstack().fillna(0)
    df = u.reindex(pd.MultiIndex.from_product([names, tissue], names=["program", "tissue"]))
    ma = df.groupby(level=0).max().fillna(0)
    group = ["Epithelial", "MonoMac", "T", "B", "Plasma", "Fibroblast", "Endothelial", "Other"]
    sel = df[group[:-1]].copy()
    sel["Other"] = 1 - sel.sum(axis=1, min_count=1)
    marker = book.set_index("short").lead
    colors = [LINE[l] for l in group[:-1]] + ["#9286A0"]
    scores = sel.to_numpy().reshape(85, len(tissue), 8)
    order = leaves_list(
        linkage(np.nan_to_num(scores).reshape(85, -1), method="ward", optimal_ordering=True)
    )
    for j, ids in enumerate([order[:43], order[43:]]):
        x = 91.5 * j
        a = p.panel(
            "AB"[j],
            (x, 0, 91.5, 223),
            ["Cellular sources by tissue", "Cellular sources by tissue"][j],
            (40, 19, 4.8, 6),
        )
        y = scores[ids]
        nn = len(ids)
        for i in range(8):
            values = y[:, i, :]
            for idx in range(len(group)):
                left = np.nansum(values[:, :idx], 1)
                a.barh(
                    np.arange(nn),
                    values[:, idx] * 0.93,
                    left=i - 0.465 + left * 0.93,
                    height=0.88,
                    color=colors[idx],
                    lw=0,
                )
            ix = np.isnan(values[:, 0])
            if ix.any():
                a.scatter(
                    [i] * sum(ix), np.flatnonzero(ix), color="black", marker="x", s=11, lw=0.7
                )
        a.set(xlim=(-0.5, 7.5), ylim=(42.5, -0.5), xticks=range(8), yticks=range(nn))
        a.set_yticklabels([names[i] for i in ids])
        a.set_xticklabels(labels, rotation=48, ha="left", rotation_mode="anchor")
        a.tick_params(axis="both", length=0, pad=1.6)
        a.xaxis.tick_top()
        for sp in a.spines.values():
            sp.set_visible(False)
        a.text(-0.04, 1.016, "Program", ha="right", weight="bold", transform=a.transAxes)
        if j == 0:
            for i, label in enumerate(["Epithelium", "Mono/mac", "T cells", "B cells"]):
                p.fig.add_artist(
                    mpl.patches.Rectangle(
                        ((2 + i * 22.5) / 183, 1 - 220.4 / 244),
                        2 / 183,
                        2 / 244,
                        transform=p.fig.transFigure,
                        fc=colors[i],
                        lw=0,
                    )
                )
                p.fig.text((6 + i * 22.5) / 183, 1 - 220.7 / 244, label, fontsize=9, va="bottom")
        else:
            for i, (pos, label) in enumerate(
                zip([92, 110, 132, 161], ["Plasma", "Fibroblast", "Endothelium", "Other"])
            ):
                p.fig.add_artist(
                    mpl.patches.Rectangle(
                        (pos / 183, 1 - 220.4 / 244),
                        2 / 183,
                        2 / 244,
                        transform=p.fig.transFigure,
                        fc=colors[i + 4],
                        lw=0,
                    )
                )
                p.fig.text((pos + 4) / 183, 1 - 220.7 / 244, label, fontsize=9, va="bottom")
    a = p.panel("C", (0, 223, 183, 21), "Contributor weights", (46, 5, 4, 6))
    vals = (
        tab("atlas")
        .query('program=="Epithelial stress" and tissue=="Skin" and modality=="cell"')
        .set_index("lineage")
        .share
    )
    prev = 0.0
    for i, key in enumerate(group):
        num = vals.get(key, 0) if i < 7 else 1 - prev
        a.barh([0], [num], left=prev, height=0.8, color=colors[i])
        prev += num
    a.set(
        xlim=(0, 1),
        xticks=[0, 0.25, 0.5, 0.75, 1],
        xticklabels=["0", "25", "50", "75", "100%"],
        yticks=[],
    )
    a.spines.left.set_visible(False)
    p.fig.text(1 / 183, 1 - 236 / 244, "Skin epithelial stress", size=9)
    save(p)


if __name__ == "__main__":
    build76()
