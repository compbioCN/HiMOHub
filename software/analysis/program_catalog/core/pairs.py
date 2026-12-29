from info import *
from scipy.stats import wilcoxon, false_discovery_control
from itertools import combinations

x = read(P / "all_sample_strata.tsv.gz").merge(
    readx("sites.tsv")[["site", "tissue"]].drop_duplicates().rename(columns={"site": "organ"}),
    on="tissue",
)
x = x[x.role.eq("donor_count") & x.organ.ne("")]
m = (
    x.groupby("organ")
    .agg(sources=("block", "nunique"), profiles=("n", "sum"), codes=("donor", "nunique"))
    .reset_index()
)
save(m, "linkage.tsv")
a = (
    x[["uid", "project", "donor", "modality", "organ"]]
    .merge(read(P / "composition_lineage.tsv.gz"))
    .drop(columns="uid")
    .groupby(["project", "donor", "modality", "organ"])
    .sum()
)
a = a[a.sum(axis=1) >= 100]
z = 100 * a.div(a.sum(axis=1), axis=0)
rows = []
paths = []
for k, v in combinations(sorted(x.organ.unique()), 2):
    if k not in a.index.levels[-1] or v not in a.index.levels[-1]:
        continue
    try:
        u = z.xs(k, level=-1)
        t = z.xs(v, level=-1)
    except:
        continue
    ids = u.index.intersection(t.index)
    u = u.loc[ids]
    t = t.loc[ids]
    d = t - u
    for (b, mode), e in d.groupby(level=[0, 2]):
        if len(e) < 5:
            continue
        path = k + " / " + v
        paths.append(dict(project=b, modality=mode, pair=path, n=len(e)))
        for gene in d.columns:
            l = u.loc[e.index, gene]
            r = t.loc[e.index, gene]
            p = wilcoxon(e[gene], method="auto").pvalue if (e[gene] != 0).any() else 1.0
            rows.append(
                [
                    b,
                    mode,
                    path,
                    gene,
                    len(e),
                    l.mean(),
                    r.mean(),
                    e[gene].mean(),
                    e[gene].median(),
                    p,
                ]
            )
r = pd.DataFrame(rows, columns="project modality pair lineage n left right delta median p".split())
r["q"] = false_discovery_control(r.p)
save(r, "paired_anatomy.tsv")
save(pd.DataFrame(paths), "links.tsv")
print(pd.DataFrame(paths).to_string(index=False))
for pair, g in r.query("q<0.05").groupby("pair"):
    print(
        pair,
        g.sort_values("delta")
        .iloc[[0, -1]][["lineage", "delta", "q"]]
        .round(3)
        .to_numpy()
        .tolist(),
    )
