from base import *
import shutil
from scipy.stats import false_discovery_control as fdr, t

sys.path.insert(0, str(D))
from common import linear
from math import sqrt

z = read(R / "models.tsv")
a = read(R / "plot_donor.tsv.gz")
res = []
perdonor = []
for p, g, l in [
    ("0e5c75_ileum", "CXCL9", "MonoMac"),
    ("5e9d99_ileum", "CXCL9", "MonoMac"),
    ("9fcb0b_gingiva", "MZB1", "Plasma"),
]:
    r = z[z.p.eq(p) & z.cluster.eq("Total")].iloc[0]
    b = read(D / "models" / (r.tag + ".donors"))
    m = read(D / "models" / (r.tag + ".design"))
    sub = a[a.p.eq(p) & a.gene.eq(g)]
    total = sub.groupby("sid").cpm.sum()
    y = sub[sub.lineage == l].set_index("sid").loc[b.sid].reset_index()
    y["total"] = y.sid.map(total)
    y["group"] = np.where(y.case == 0, "Ref", b.inflammation.replace("", "Case"))
    perdonor.append(y)
    for k in ["cpm", "total"]:
        x = y[k].values
        t0 = linear(m, x)
        d = np.equal(y.case.values, 1)
        full = x[d].mean() - x[~d].mean()
        drop = np.array(
            [
                (x[d].sum() - x[i]) / (d.sum() - 1) - x[~d].mean()
                if d[i]
                else x[d].mean() - (x[~d].sum() - x[i]) / ((~d).sum() - 1)
                for i in range(len(y))
            ]
        )
        res.append(
            [
                p,
                g,
                l,
                k,
                full,
                *t0,
                min(drop),
                max(drop),
                int((x[d] > 0).sum()),
                int((x[~d] > 0).sum()),
            ]
        )
write(pd.concat(perdonor), "selected_donor.tsv")
dr = pd.DataFrame(
    res,
    columns="p gene lineage level full adjusted lo hi pval drop_min drop_max det_case det_ref".split(),
)
write(dr, "sensitivity.tsv")
print(dr.round(3).to_string(index=False))
t = read(D / "effects.tsv")
s = read(D / "sets.tsv").head(7)
m = z[["p", "dx", "cluster", "block", "tissue", "project"]]
t = t[t.signature.isin(s.key) & ~t.cluster.str.contains(r"\.") & t.cluster.ne("Total")].merge(
    m, on=["p", "dx", "cluster"], validate="m:1"
)
# Select a single highest minimum-arm study per disease, lineage and program based on metadata, not effect.
t["smaller"] = np.minimum(t.cases, t.n - t.cases)
v = t.sort_values(["smaller", "n", "p"], ascending=[False, False, True]).drop_duplicates(
    ["dx", "cluster", "signature"]
)
pair = v[v.dx == "08.01"].merge(
    v[v.dx == "02.01"], on=["cluster", "signature"], suffixes=("_PD", "_CD")
)
pair = pair[pair.block_PD != pair.block_CD].copy()
pair["conjunction_p"] = np.where(
    pair.beta_PD * pair.beta_CD > 0, np.maximum(pair.pval_PD, pair.pval_CD), 1.0
)
pair["q_pair"] = fdr(pair.conjunction_p)
write(pair, "shared.tsv")
print(
    pair.nsmallest(3, "q_pair")[
        ["cluster", "signature", "beta_PD", "beta_CD", "conjunction_p", "q_pair"]
    ]
)
write(t, "programs.tsv")
h = Hub()
test = pd.read_sql("select * from effects", h.c)
out = []
for mod, x in test[test.split != "discovery"].groupby("module"):
    if len(x) < 3:
        continue
    u = x.assign(size=x.n1 + x.n0).sort_values(["size", "project"], ascending=[False, True])
    for k, vv in [("all", u), ("largest", u.iloc[1:])]:
        n = len(vv)
        mean = vv.effect.mean()
        span = tstat = (
            __import__("scipy").stats.t.ppf(0.975, n - 1) * vv.effect.std(ddof=1) / sqrt(n)
        )
        out.append(
            [
                mod,
                k,
                u.project.iloc[0],
                u["size"].iloc[0],
                u.unit.iloc[0],
                n,
                mean,
                mean - span,
                mean + span,
                int((u["size"] == u["size"].iloc[0]).sum()),
            ]
        )
q = pd.DataFrame(out, columns="module scenario largest size unit retained mean lo hi ties".split())
write(q, "omissions.tsv")
w = q.pivot(index="module", columns="scenario", values="mean")
print("omit", len(w), w["all"].mul(w.largest).lt(0).sum())
h.close()
