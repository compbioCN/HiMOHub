from therapy import *
from itertools import combinations


def perm(x, y):
    u = np.r_[x, y]
    ss = u[np.array(list(combinations(range(len(u)), len(x))))].sum(axis=1)
    a = ss / len(x) - (u.sum() - ss) / len(y)
    return (np.abs(a) >= abs(x.mean() - y.mean()) - 1e-9).mean()


def make(method):
    sets = read(O / "Source27_bulk_genes.tsv")
    terms = {
        k: sorted(set.intersection(*[set(v.split("|")) for v in s.genes]))
        for k, s in sets.groupby("panel")
    }
    if method == "Without S100 family":
        for k in ["Epithelial", "Myeloid"]:
            terms[k] = [v for v in terms[k] if not v.startswith("S100")]
    if method.endswith("only"):
        terms["Shared"] = [method.split(" ")[0]]
    prev = pd.read_pickle(W / "core26/private/paired.pkl")[0]
    rows = []
    features = []
    zstore = {}
    for file in ["serial", "other"]:
        expr, meta = pd.read_pickle(P / (file + ".pkl"))
        for k, v in meta.items():
            if (k, "Active") not in prev:
                continue
            v = v.copy()
            if file == "serial":
                v = v.rename(columns={"week": "visit"})
                v["site"] = "Skin"
                v["drug"] = v.arm
                v.loc[v.arm.ne("Placebo"), "arm"] = "Active"
            y = expr[k].loc[v.index]
            gl = y.columns[(y[v.visit == 0].std(ddof=0) > 0.05) & y.notna().all()]
            z = (y - y[v.visit == 0].mean()) / y[v.visit == 0].std(ddof=0)
            for j, t in terms.items():
                g = [x for x in t if x in gl]
                assert len(g) == len(t)
                features.append(["GSE" + k, scope(k), j, len(g), "|".join(g)])
                v[j] = z[g].mean(axis=1)
            for arm in ["Active", "Placebo"]:
                if (k, arm) not in prev:
                    continue
                a, b = pair(k, v, visits.get(k, 16 if dx(k) == "AD" else 12), arm)
                l, h = [x[list(terms)].groupby("who").mean() for x in (a, b)]
                assert h.index.equals(l.index) and l.index.equals(prev[k, arm][2].index)
                for time, r in [("Change", h - l), ("Baseline", l), ("Follow-up", h)]:
                    zstore[k, arm, time] = r
                    u = r.corr(method="spearman").loc["Shared"]
                    rows.append(
                        [
                            "GSE" + k,
                            scope(k),
                            dx(k),
                            arm,
                            time,
                            len(r),
                            u.Epithelial,
                            u.Myeloid,
                            u.Epithelial - u.Myeloid,
                        ]
                    )
    t = pd.DataFrame(
        rows, columns="study organ disease arm time people epithelial myeloid difference".split()
    )
    return t.query('arm=="Active" and time=="Change"').assign(analysis=method)


out = []
coef = []
for method in ["Common", "Without S100 family", "S100A8 only", "S100A9 only"]:
    u = make(method)
    assert u.people.sum() == 411
    out.append(u)
    for a, b in [("Skin", "Joint"), ("Skin", "Gut"), ("Gut", "Joint")]:
        x = u[u.organ == a].difference.values
        y = u[u.organ == b].difference.values
        coef.append([method, a, b, x.mean(), y.mean(), x.mean() - y.mean(), perm(x, y)])
a = save(pd.concat(out), "fixed")
c = pd.DataFrame(coef, columns="analysis first second mean1 mean2 beta p".split())
c["q"] = stats.false_discovery_control(c.p)
print(save(c, "permutation").round(5).to_string(index=False))
