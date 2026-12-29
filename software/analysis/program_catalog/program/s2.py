from art import *


def plot():
    f = Sheet("S2")
    p = f.panel
    ls = ["T", "MonoMac", "Endothelial", "Fibroblast", "Mural"]
    names = ["T cells", "MonoMac", "Endothelium", "Fibroblasts", "Mural cells"]
    colors = [BLUE, PURPLE]
    bounds = df("density")
    maps = np.load(here / "density.npz")["x"]
    for i, (k, n) in enumerate(zip(ls, names)):
        x = i * 36.6
        a = p(
            (x, 0, 36.6, 78),
            n,
            "density",
            "Within-lineage UMAP of "
            + n
            + " with single cells above in blue and nuclei below in violet. The maps use identical coordinates. Color intensity scales to the local density within each assay. Both maps exclude all low-confidence profiles.",
            (1, 8, 1, 36),
        )
        for j in range(2):
            b = f.q.sub((x + 1, 44, 34.6, 32.5)) if j else a
            v = maps[2 * i + j]
            c = colors[j]
            hi = np.quantile(v[v > 0], 0.98)
            img = mpl.colors.LinearSegmentedColormap.from_list(
                "density", ["#ffffff", c, "#142748" if not j else "#392a60"]
            )
            b.imshow(
                (np.clip(v / hi, 0, 1)) ** 0.42, cmap=img, aspect="auto", interpolation="lanczos"
            )
            b.axis("off")
            mark(
                b,
                0.015,
                0.98,
                "Cell" if not j else "Nucleus",
                bbox=dict(facecolor="white", edgecolor="none", pad=0.35),
            )
    z = df("identity")
    m = df("modules")
    w = m.groupby(["modality", "lineage", "block"])[m.columns[4:]].median().reset_index()
    extract("specificity", w)
    for j, k in enumerate(ls):
        n = "MNP" if j == 1 else cl[k]
        a = p(
            (36.6 * j, 78, 36.6, 49),
            n + " markers",
            "specificity",
            "Enrichment of the 12 "
            + names[j]
            + " markers relative to the remaining pooled lineages in the same sample. Each dot is a source median after aggregating repeat samples by donor. The vertical scale is the difference in log2(1 + CPM). MNP denotes monocytes and macrophages.",
            (11.5, 13, 3, 8),
        )
        q = w[w.lineage == k]
        dots(
            a,
            [q[q.modality == tt]["score_" + k] for tt in ["cell", "nucleus"]],
            "Log ratio",
            ["Cell", "Nuc."],
            colors,
        )
        note(a, f)
    for i, k in enumerate(ls):
        m = z[(z.expected == k) & (z.lineage == k)].sort_values("effect_nucleus")
        a = p(
            (36.6 * i, 127, 36.6, 63),
            cl[k] + " q < 0.05",
            "identity",
            "Source median enrichments for "
            + names[i]
            + " markers. Single cells in blue and nuclei in violet. Of 60 prespecified marker and parent combinations, 53 showed enrichment by one-sided signed-rank testing in both assays after BH correction over all 300 marker and lineage pairs. An asterisk indicates BH q < 0.05.",
            (17.6, 8, 3, 11),
        )
        y = np.arange(len(m))
        a.hlines(y, m.effect_cell, m.effect_nucleus, lw=0.8, color="#9cabb5")
        a.scatter(m.effect_cell, y, s=10, c=BLUE)
        a.scatter(m.effect_nucleus, y, s=10, c=PURPLE)
        a.set(
            yticks=y,
            yticklabels=[r.gene + ("*" if r.q < 0.05 else "") for r in m.itertuples()],
            xlim=(-0.6, 8.65),
            xticks=[0, 4, 8],
            xlabel="Log ratio",
            ylim=(-0.59, len(m) - 0.41),
        )
        a.tick_params(axis="y", length=0)
    for j, t in enumerate(["cell", "nucleus"]):
        u = w[w.modality == t].groupby("lineage")[w.columns[3:]].median().reindex(ls)
        u.index = [cl[k] for k in ls]
        u.columns = u.index
        f.heat(
            (j * 55, 190, 55, 57),
            ["Cell identity", "Nuclear identity"][j],
            "specificity",
            "Rows are annotated lineages and columns are marker groups. Source-weighted median log ratios are shown for each group. The strongest median signal is on the annotated diagonal across all five populations.",
            u,
            (-7, 7),
            pad=(11, 8, 11, 13),
        )
    t = (
        df("same_tissue")
        .groupby(["lineage", "tissue", "modality"])
        .score.median()
        .unstack()
        .dropna()
        .reset_index()
    )
    a = p(
        (110, 190, 73, 57),
        "Shared tissues",
        "same_tissue",
        "Identically named lineage and tissue pairs measured by both assays. Each row is a median across available sources. Endometrium and lung parenchyma cover all five lineages. Tissue cohorts can differ by donor and disease. C. liver is the caudate lobe.",
        (24, 9, 4, 12),
    )
    tissues = [
        "endometrium",
        "lung parenchyma",
        "respiratory airway",
        "kidney",
        "liver",
        "caudate lobe of liver",
    ]
    for i, k in enumerate(tissues):
        u = t[t.tissue == k]
        for row in u.itertuples():
            j = ls.index(row.lineage)
            a.scatter(j - 0.14, i, s=abs(row.cell) * 7, c=BLUE, lw=0.33, edgecolor="white")
            a.scatter(j + 0.14, i, s=abs(row.nucleus) * 7, c=PURPLE, lw=0.33, edgecolor="white")
    a.set(
        yticks=np.arange(6),
        yticklabels=["Endometrium", "Lung", "Airway", "Kidney", "Liver", "C. liver"],
        ylim=(5.6, -0.6),
        xlim=(-0.5, 4.5),
    )
    a.set_xticks(np.arange(5), [cl[k] for k in ls], rotation=40, ha="right", rotation_mode="anchor")
    hide(a)
    f.md[-1]["legend"] += (
        " Blue and violet mark cells and nuclei. Area encodes median marker enrichment. All 22 matched contexts have positive medians in both assays."
    )
    f.save()


if __name__ == "__main__":
    plot()
