from strength import *
from itertools import combinations

sigs = sorted(U["PF036"])


def pairs(xx, sigs):
    return [
        pd.DataFrame(
            {f"{g}-{h}": v[g] - v[h] for g, h in combinations(sigs, 2) if g in v and h in v}
        )
        for v in xx
    ]


cs = [G[d, "skin", 12] - G[d, "skin", 0] for d in arms]
a = adjusted(pairs(cs, sigs), imp)
b = adjusted(pairs(ext, sigs), [sel[k].reindex(v.index) for v, k in zip(ext, keys)])
print(pd.concat([a, b], axis=1).round(5).head(12))
for dd in cs + ext:
    print(
        "CHIREL", dd.CHI3L2.mean(), dd.NIBAN1.mean(), stats.ttest_rel(dd.CHI3L2, dd.NIBAN1).pvalue
    )
