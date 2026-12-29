from piloto import *

for k in ["A20", "A21"] + keys:
    print(
        "PF036",
        k,
        [
            t
            for t in book.loc["PF036"].genes.split("|")
            if t in read("work/" + k + ".rank.tsv").gene.values
        ],
    )


def genedelta(k):
    v = read("work/" + k + ".rank.tsv").set_index("gene")
    b = a[a.model == k]
    y = []
    for arm in ["control", "case"]:
        z = b[b.arm == arm]
        y.append(v.T.loc[z.sid].set_axis(z.pair))
    return y[1] - y[0]


ext = [genedelta(k) for k in keys]
shared = sorted(set.intersection(*(set(v) for v in ext)))
for loc in ["skin", "blood"]:
    gg = [G[d, loc, 12] - G[d, loc, 0] for d in arms]
    imp = [(1 - P[d, "skin", 12] / P[d, "skin", 0]) for d in arms]
    vars = sorted(set.intersection(*(set(v) for v in gg)))
    z = adjusted([v[vars] for v in gg], imp)
    print("genes", loc, z.loc[U["PF036"]].round(6))
print(
    "external",
    adjusted([v[shared] for v in ext], [sel[k].reindex(v.index) for v, k in zip(ext, keys)])
    .reindex(U["PF036"])
    .round(5),
)
q = sorted(set(U["PF036"]).intersection(shared))
print(q)
G36 = [v[q].mean(axis=1).to_frame("G36") for v in ext]
print(adjusted(G36, [sel[k].reindex(v.index) for v, k in zip(ext, keys)]))
for loc in ["skin", "blood"]:
    gg = [G[d, loc, 12] - G[d, loc, 0] for d in arms]
    imp = [(1 - P[d, "skin", 12] / P[d, "skin", 0]) for d in arms]
    z = adjusted([v[q].mean(axis=1).to_frame("G36") for v in gg], imp)
    print(loc, z)
for d in arms:
    print("PASI", d, P[d, "skin", 0].describe())
    print(
        "∆PASI corr with baseline",
        stats.spearmanr(P[d, "skin", 0], 1 - P[d, "skin", 12] / P[d, "skin", 0]),
    )
