from strength import *


def contrast(v):
    s = v[[i for i in v.columns if i in book.loc["PF036"].genes.split("|")]]
    q = s.drop(columns=["CHI3L2"]).mean(axis=1)
    return pd.DataFrame({"CHI3L2": s.CHI3L2, "Others": q, "Residual": s.CHI3L2 - q})


for typ in ["skin", "blood"]:
    y = [contrast(G[d, typ, 12] - G[d, typ, 0]) for d in arms]
    print(typ)
    print(adjusted(y, imp))
q = [contrast(v) for v in ext]
print(adjusted(q, [sel[k].reindex(v.index) for v, k in zip(ext, keys)]))
for k in [
    "A1073",
    "A1074",
    "A16",
    "A15",
    "A258",
    "A259",
    "B122",
    "B123",
    "B124",
    "A1049",
    "A1050",
    "A1051",
    "A1109",
    "A1110",
]:
    v = genedelta(k)
    if "CHI3L2" in v:
        print(k, "%.4f %.4g" % (v.CHI3L2.mean(), stats.ttest_1samp(v.CHI3L2, 0).pvalue))
for d in arms:
    for w in [1, 12]:
        x = G[d, "skin", w] - G[d, "skin", 0]
        y = G[d, "blood", w] - G[d, "blood", 0]
        print(
            d,
            w,
            *(
                round(v, 3)
                for v in [
                    x.CHI3L2.mean(),
                    y.CHI3L2.mean(),
                    stats.ttest_rel(x.CHI3L2, y.CHI3L2).pvalue,
                ]
            ),
        )
