from measure import *
from itertools import combinations
from link import regression

d = pd.read_pickle(Q / "paired.pkl")
res = []
for c in d:
    m, pre, post, delta = d[c]["Gene"]
    for ex in [["CD69"], ["CCL20"], ["CD69", "CCL20"]]:

        def score(v):
            h = [
                v[["T " + g for g in genesets[k] if g not in ex]].mean(axis=1)
                for k in ["Residency", "T17"]
            ]
            return h[0] - h[1]

        a = m.join(pd.DataFrame({"change": score(delta), "start": score(pre)})).dropna()
        for arm, h in a.groupby("arm"):
            avg = h.groupby("donor").change.mean()
            if len(avg) >= 6:
                res.append([c, ",".join(ex), arm, len(h), len(avg), *test(avg)])
        if c == "282122":
            t = a[a.arm.isin(["II", "IN"])].copy()
            t["clear"] = t.arm.eq("IN").astype(float)
            for lab, cov in [("IN vs II", []), ("IN vs II adjusted", ["start"])]:
                res.append([c, ",".join(ex), lab, *regression(t, "change", "clear", cov)])
z = adjust(
    pd.DataFrame(res, columns="study removed contrast segments people beta lo hi p".split()),
    [lambda i: 0],
)
export(z, "omission")
print(z.round(5).to_string(index=False))
