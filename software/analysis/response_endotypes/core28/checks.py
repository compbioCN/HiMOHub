from load28 import *
from scipy import stats

r = pd.read_table(O / "Transfer28_coupling.tsv")
a = r.query('panel=="Full" and subset=="All"')
print(a.groupby("tissue").people.sum())
s = []
for nm, u in a.groupby("tissue"):
    k = sum(u.difference > 0)
    n = len(u)
    z = stats.binomtest(k, n)
    s.append([nm, n, k, u.people.sum(), u.difference.mean(), *z.proportion_ci(), z.pvalue])
d = pd.DataFrame(
    s, columns="tissue series positive pairs mean_delta lo_fraction hi_fraction p".split()
)
d["q"] = stats.false_discovery_control(d.p)
output(d, "sign")
print(d)
x = pd.read_pickle(P / "bootstrap.pkl")
rows = []
for method in ("Full", "Shared genes", "No other S100"):
    for sel in ("All", "PsA"):
        if ("304063", "Synovium", sel, method) not in x:
            continue
        a = x["171012", "Skin", "All", method][:, 2]
        b = x["304063", "Synovium", sel, method][:, 2]
        q = a - b
        rows.append(
            [
                method,
                sel,
                a[0],
                b[0],
                q[0],
                *np.quantile(q[1:], [0.025, 0.975]),
                min(1, 2 * (1 + min(sum(q[1:] >= 0), sum(q[1:] <= 0))) / len(q)),
            ]
        )
a = pd.DataFrame(rows, columns="panel subset skin joint difference lo hi p_boot".split())
c = (
    pd.read_table(O / "Transfer28_test.tsv")
    .query('test=="Infliximab"')
    .rename(columns={"synovium": "joint", "gap": "difference"})
    .assign(subset="All", drug="Infliximab")
)
a = a.assign(drug="Secukinumab", valid_draws=9999)
a = pd.concat([a, c[a.columns]], ignore_index=True)
a["q_boot"] = stats.false_discovery_control(a.p_boot)
output(a, "RNA")
print(a)
# Show the failed baseline SD gate explicitly in the study-level overview.
d = pd.read_pickle(P / "pairs.pkl")
rows = []
for (k, site), (b, t, dx) in d.items():
    for g in panels["Shared"]:
        x = b[g]
        rows.append(
            [
                "GSE" + k,
                site,
                g,
                len(b),
                x.std(ddof=0),
                x.std(ddof=0) > 0.05,
                x.max(),
                sum(x.eq(x.max())),
                (t[g] - x).mean(),
            ]
        )
output(
    pd.DataFrame(
        rows,
        columns="study tissue gene n baseline_sd eligible maximum tied_high mean_change".split(),
    ),
    "range",
)
