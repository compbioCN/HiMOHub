from himofig import *
from matplotlib.colors import LinearSegmentedColormap, ListedColormap, to_rgb
from matplotlib.patches import Rectangle
from scipy.cluster.hierarchy import linkage, leaves_list, dendrogram
from scipy.spatial.distance import pdist
from matplotlib import patheffects as pe

R = HERE / "landscape"
H = ROOT / "program_catalog"
D = H / "discovery"


def read(f):
    return pd.read_table(f, dtype={"dx": str})


def write(x, f):
    x.to_csv(R / f, sep="\t", float_format="%.9g", index=False)


book = read(H / "atlas13/plate_index.tsv").set_index("signature")
book.loc["PF036", ["name", "short"]] = ["CHI3L2-associated response", "CHI3L2 response"]
a = read(HERE / "portal/derived/clusters.tsv").set_index("cluster")
lb = (
    read(ROOT / "reference_atlas/report/Atlas_global_lineages.tsv")
    .set_index("lineage")
    .label.to_dict()
)
short = {
    **lb,
    "MonoMac": "Myeloid MNP",
    "OPC": "OPCs",
    "HSPC": "HSPCs",
    "Platelet": "Platelets / MKs",
    "Plasma": "Plasma cells",
    "Glia": "Other glia",
    "Oligodendrocyte": "Oligodendroglia",
    "ILC": "ILCs",
    "DC": "DCs",
    "NK": "NK cells",
    "Neuron": "Neurons",
    "Cholangiocyte": "Cholangiocytes",
    "Cardiomyocyte": "Cardiomyocytes",
}
seq = "T NK ILC B Plasma HSPC Platelet Erythroid MonoMac DC Neutrophil Eosinophil Basophil Mast Microglia Astrocyte Neuron OPC Oligodendrocyte Glia Cardiomyocyte Mural Endothelial Fibroblast Stellate Adipocyte Chondrocyte Odontoblast Mesothelial Melanocyte Hepatocyte Cholangiocyte Epithelial".split()
assert set(seq) == set(a.lineage)
cc = [k for i in seq for k in sorted(a.index[a.lineage == i])]
a = a.loc[cc]
assert a.n.sum() == 23031807
n, S = [
    pd.read_table(ROOT / f"program_families/atlas/cluster_{s}.tsv", index_col=0).loc[cc, book.index]
    for s in ("coverage", "score")
]
assert (n.le(a.n, axis=0)).all().all() and n.shape == (258, 85)
assert not ((n > 0) & S.isna()).any().any()


def pooled(x):
    return x.groupby(a.lineage).sum().loc[seq]


T = ((pooled(n * S)) / pooled(n)).T
S = S.T


def std(x):
    return x.sub(x.mean(axis=1), axis=0).div(x.std(axis=1, ddof=0), axis=0)


U = std(T)
V = std(S)
tree = linkage(pdist(U.fillna(0), "euclidean"), method="average", optimal_ordering=True)
order = T.index[leaves_list(tree)]
pan = read(D / "pan.tsv").query('kind=="Full"').set_index("family").reindex(order)
bulk = read(D / "replicated.tsv").query('kind=="Full"').copy()
dx = dict(
    zip(
        "01.01 01.02 01.03 01.04 01.05 01.06 01.07 01.08 01.11 02.01 02.02 02.04 02.06 03.01 03.02 03.05 04.01 06.01 06.02 06.06 07.01 07.02 07.04 07.05 08.01 08.04 08.09 09.01".split(),
        "RA SLE AS SjD SSc PM DM Behçet Still CD UC AIH MASH Asthma COPD Rhinitis MS PsO ADerm HS IgAN LN IC Endom Perio OLP Pulpitis Sepsis".split(),
    )
)
assert not set(bulk.dx) - set(dx)
pan["name"] = book.name
bulk["name"] = bulk.family.map(book.name)
bulk["setting"] = (
    bulk.dx.map(dx)
    + " "
    + bulk.site.replace(
        {
            "Intestine_unspecified": "gut",
            "Airway_epithelium": "airway",
            "White_matter": "WM",
            "Tubulointerstitium": "kidney",
            "Oral_mucosa": "oral",
        }
    ).map(lambda s: s.lower() if s not in ("WM", "PBMC") else s)
)
bulk["support"] = (
    np.where(bulk.q < 0.05, np.minimum(-np.log10(bulk.q.clip(1e-150)), 6), 0) * bulk.direction
)
cols = bulk.sort_values(["dx", "site"]).setting.drop_duplicates().tolist()
bmat = bulk.pivot(index="family", columns="setting", values="support").loc[:, cols].reindex(order)
keep = bmat.columns[(bmat.abs() > 0).any()]
sct = read(H / "program/pc_disease.tsv")
found = sct[sct.q < 0.05].copy()
sct["name"] = sct.program.map(book.name)
lab = book.loc[order].copy()
lab["peak_lineage"] = T.idxmax(axis=1).map(lb)
lab["peak_subtype"] = S.idxmax(axis=1).map(a.name)
lab["bulk_pan_q"] = pan.q
lab["cell_BH"] = lab.index.map(found.groupby("program").cluster.apply(" | ".join))
write(lab.reset_index(), "catalog.tsv")


def long(f, mat, z, counts, field, legend):
    x = (
        mat.loc[order]
        .rename_axis(index="program", columns=field)
        .stack(future_stack=True)
        .rename("score")
        .reset_index()
    )
    x["z"] = z.loc[order].values.ravel()
    x["measured"] = counts.loc[order].values.ravel().astype(int)
    x.program = x.program.map(book.name)
    x["label"] = x[field].map(legend)
    write(x, f)


long("subtype.tsv", S, V, n.T, "subtype", a.name)
long("lineage.tsv", T, U, pooled(n).T, "class", lb)
write(bulk.drop(columns=["kind", "family", "diagnosis"]), "tissue.tsv")
write(sct.drop(columns=["program"]), "recurrence.tsv")
write(pan.reset_index(drop=True).drop(columns="kind").dropna(subset=["q"]), "pan.tsv")
print(len(cols), len(keep), len(found), T.isna().sum().sum(), len(pan.dropna(subset=["q"])))


def palette(seq):
    return LinearSegmentedColormap.from_list("color", seq).with_extremes(bad="#d6dde2")


zmap = palette(["#264e82", "#82c3ce", "#fbfaf4", "#f3bb71", "#b62c44"])
qmap = palette(["#1a508b", "#86b8d4", "#ffffff", "#ef9981", "#a02242"])


def text(p, x, y, t, **kw):
    p.fig.text(x / p.w, 1 - y / p.h, t, va=kw.pop("va", "center"), ha=kw.pop("ha", "left"), **kw)


def ramp(p, x, y, w, c, t, lo, hi):
    a = p.sub((x, y, w, 2.25))
    a.imshow(np.linspace(0, 1, 256)[None, :], cmap=c, aspect="auto")
    a.axis("off")
    text(p, x - 2, y + 1, t, ha="right")
    for f, v in zip([0, 0.5, 1], [lo, "0", hi]):
        text(p, x + w * f, y + 5, v, ha="center")


def mat(p, x, y, w, h, r, c, lim):
    ax = p.sub((x, y, w, h))
    ax.imshow(
        r, cmap=c, vmin=-lim, vmax=lim, aspect="auto", interpolation="nearest", resample=False
    )
    ax.axis("off")
    return ax


def stripe(p, x, y, w, colors):
    a = p.sub((x, y, w, 2))
    a.imshow(np.array([[to_rgb(c) for c in colors]]), interpolation="nearest", aspect="auto")
    a.axis("off")


def striplabels(p, x, y, w, labels, rot=90, step=1):
    for j, v in enumerate(labels):
        if j % step == 0:
            text(p, x + w * (j + 0.5) / len(labels), y, v, rotation=rot, ha="center", va="bottom")


def big():
    p = Page("LANDSCAPE", 420)
    p.w = p.width = 466
    p.fig.set_size_inches(p.w / 25.4, p.h / 25.4)
    y = 98
    h = 318
    xs = 137
    ws = 68
    xt = 209
    wt = 148
    xb = 361
    wb = 100
    ass = R / "integrated.tsv"
    for k, x, title in [
        ("A", 0, "Consensus programs"),
        ("B", xs - 1, "33 cell classes"),
        ("C", xt - 1, "258 named subtypes"),
        ("D", xb - 1, "Tissue replication"),
    ]:
        text(p, x + 1, 4, k, fontsize=14, weight="bold")
        text(p, x + 7, 4, title, weight="bold", size=11)
    text(p, 16, 91, "Program", weight="bold")
    text(p, 81, 91, "Representative genes", weight="bold")
    text(p, 125, 82, "Sources", rotation=90, ha="center", weight="bold")
    text(p, 132, 82, "Pan q", rotation=90, ha="center", weight="bold")
    ramp(p, 164, 10, 34, zmap, "Row z", "−2", "2")
    ramp(p, 420, 10, 33, qmap, "Signed −log10 q", "−6", "6")
    for x, v, c in [
        (16, "Not tested", "#d6dde2"),
        (50, "Tested, q ≥ 0.05", "white"),
        (91, "q < 0.05 (pan)", PURPLE),
    ]:
        ax = p.sub((x, 10, 3, 3))
        ax.add_patch(Rectangle((0, 0), 1, 1, color=c, ec=None))
        ax.set(xticks=[], yticks=[])
        [sp.set_visible(True) for sp in ax.spines.values()]
        text(p, x + 4.5, 11.5, v)
    tr = p.sub((1, y, 12, h))
    d = dendrogram(
        tree, orientation="left", no_labels=True, ax=tr, link_color_func=lambda x: "#45627c"
    )
    tr.invert_yaxis()
    tr.axis("off")
    [l.set_linewidth(0.45) for l in tr.collections]
    for j, k in enumerate(order):
        yy = y + (j + 0.5) * h / 85
        if j % 2 == 0:
            p.fig.patches.append(
                Rectangle(
                    (15 / p.w, 1 - (yy + h / 170) / p.h),
                    120 / p.w,
                    h / 85 / p.h,
                    fc="#f2f6fa",
                    lw=0,
                    transform=p.fig.transFigure,
                    zorder=-1,
                )
            )
        r = lab.loc[k]
        text(p, 15.4, yy, r["name"], weight="bold" if r.bulk_pan_q < 0.05 else "normal")
        text(p, 81, yy, " · ".join(r.representatives.split("|")[:2]))
        text(p, 125, yy, str(r.sources), ha="center")
        if r.bulk_pan_q < 0.05:
            # A colored point is a significance mark. All text uses black ink.
            p.fig.add_artist(
                mpl.patches.Ellipse(
                    (132 / p.w, 1 - yy / p.h),
                    1 / p.w,
                    1 / p.h,
                    transform=p.fig.transFigure,
                    facecolor=PURPLE,
                    edgecolor="none",
                )
            )
        if pd.isna(r.bulk_pan_q):
            text(p, 132, yy, "–", ha="center")
    mat(p, xs, y, ws, h, U.loc[order], zmap, 2)
    stripe(p, xs, y - 2.5, ws, [LINE[i] for i in seq])
    # Two rows of slanting leaders keep all labels readable at the printed size.
    for j, i in enumerate(seq):
        xx = xs + ws * (j + 0.5) / 33
        yy = y - 3.4 - (j % 2) * 31
        if j % 2:
            p.fig.lines.append(
                mpl.lines.Line2D(
                    [xx / p.w, xx / p.w],
                    [1 - (y - 3) / p.h, 1 - (yy + 1) / p.h],
                    lw=0.46,
                    color=LINE[i],
                    transform=p.fig.transFigure,
                )
            )
        text(p, xx, yy, short[i], ha="center", va="bottom", rotation=90)
    a1 = mat(p, xt, y, wt, h, V.loc[order], zmap, 2)
    stripe(p, xt, y - 2.5, wt, a.color.tolist())
    cuts = np.array([sum(a.lineage == i) for i in seq]).cumsum()
    for cut in cuts[:-1]:
        a1.axvline(cut - 0.5, lw=0.6, color="white")
    pp = np.r_[0, cuts[:-1]]
    for j, i in enumerate(seq):
        xx = xt + wt * (pp[j] + cuts[j]) / 516
        x0 = xt + wt * (j + 0.5) / 33
        text(p, x0, 81, short[i], ha="center", va="bottom", rotation=90)
        p.fig.lines.append(
            mpl.lines.Line2D(
                [x0 / p.w, xx / p.w],
                [1 - 82 / p.h, 1 - (y - 3) / p.h],
                lw=0.56,
                color=LINE[i],
                transform=p.fig.transFigure,
            )
        )
    mat(p, xb, y, wb, h, bmat, qmap, 6)
    for j, v in enumerate(cols):
        xx = xb + wb * (j + 0.5) / len(cols)
        yy = y - 1 - j % 2 * 33
        if j % 2:
            p.fig.lines.append(
                mpl.lines.Line2D(
                    [xx / p.w, xx / p.w],
                    [1 - (y - 0.2) / p.h, 1 - (yy + 0.25) / p.h],
                    lw=0.38,
                    color="#abc2d1",
                    transform=p.fig.transFigure,
                )
            )
        text(p, xx, yy, v, rotation=90, ha="center", va="bottom")
    for dx1 in np.where(np.diff(pd.factorize(pd.Index([t.split(" ")[0] for t in cols]))[0]))[0]:
        p.fig.axes[-1].axvline(dx1 + 0.5, color="#bdcbd7", lw=0.28)
    # Make sure all rows are identified even in print.
    p.fig.savefig(HERE / "release/Program_landscape.pdf", dpi=600)
    p.fig.savefig(HERE / "release/Program_landscape.png", dpi=150)
    plt.close(p.fig)


def export():
    def ary(df):
        return json.loads(df.round(6).to_json(orient="values"))

    data = dict(
        classes=[lb[i] for i in seq],
        clusters=a.reset_index()[["cluster", "name", "lineage", "n", "color"]].values.tolist(),
        labels=lab.name.tolist(),
        genes=lab.representatives.tolist(),
        allGenes=lab.genes.tolist(),
        themes=lab.theme.tolist(),
        sources=lab.sources.tolist(),
        tissues=cols,
        site=ary(bmat),
        classesScore=ary(U.loc[order]),
        subtypes=ary(V.loc[order]),
        pan=json.loads(pan.q.to_json(orient="values")),
        cover=ary(n.T.loc[order]),
        siteQ=json.loads(
            bulk.pivot(index="family", columns="setting", values="q")
            .reindex(index=order, columns=cols)
            .to_json(orient="values", double_precision=15)
        ),
    )
    (R / "data.json").write_text(json.dumps(data, allow_nan=False, ensure_ascii=False))
    with pd.ExcelWriter(HERE / "release/Program_landscape.xlsx", engine="openpyxl") as x:
        for f in ["catalog", "lineage", "subtype", "tissue", "recurrence", "pan"]:
            df = read(R / (f + ".tsv")).drop(columns="signature", errors="ignore")
            df.to_excel(x, index=False, sheet_name=f)
            sh = x.sheets[f]
            sh.freeze_panes = "B2"
            sh.auto_filter.ref = sh.dimensions
            from openpyxl.utils import get_column_letter

            for j, c in enumerate(df):
                sh.column_dimensions[get_column_letter(j + 1)].width = min(
                    58, max(len(c) + 4, df[c].astype(str).str.len().max() + 1)
                )


if __name__ == "__main__":
    (HERE / "release").mkdir(exist_ok=True)
    big()
    export()
