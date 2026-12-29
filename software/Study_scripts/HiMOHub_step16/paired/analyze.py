import numpy as np, pandas as pd, pickle
from scipy import stats as st
from pathlib import Path

W = Path(__file__).resolve().parent
R = W.parents[1]
f = pd.read_table(R / "HiMOHub_step14/atlas13/names.tsv").set_index("signature")
g = {
    k: [y for y in r.genes.split("|") if y != "UTY"]
    for k, r in f.iterrows()
    if r.theme != "Sex linked"
}
i, s = g["PF004"], g["PF011"]
g["PF004"] = [a for a in i if a not in s]
g["PF011"] = [a for a in s if a not in i]
G = {
    k: [v for v in z if v not in i + s] if k not in ["PF004", "PF011"] else z for k, z in g.items()
}
data = pickle.load(open(W / "inputs.pkl", "rb"))


def scores(x):
    vals = pd.DataFrame(
        {
            k: x[x.columns.intersection(z)].mean(axis=1)
            for k, z in G.items()
            if len(z) >= 6 and len(set(z) & set(x)) >= len(z) * 0.7
        }
    )
    vals = vals.loc[:, vals.std() > 1e-7]
    vals["joint"] = st.zscore(vals["PF004"]) + st.zscore(vals["PF011"])
    return vals


def cor(a, b):
    x = a - a.mean(0)
    y = b - b.mean(0)
    return (x * y).sum(0) / np.sqrt((x * x).sum(0) * (y * y).sum(0))


def interval(r, n):
    return np.tanh(np.arctanh(r) + np.array([-1.0, 1.0]) * 1.96 / np.sqrt(n - 3))


def pval(r, n):
    return st.t.sf(np.abs(r) * np.sqrt((n - 2) / (1 - r**2)), n - 2) * 2


def testcov(k, visit, X, Y):
    keys = X.columns.intersection(Y.columns)
    a = X[keys].values
    b = Y[keys].values
    n = len(a)
    q = keys.get_loc("joint")
    x = cor(a[:, [q]], a)
    y = cor(b[:, [q]], b)
    r = cor(a, b)
    jack = []
    for j in range(n):
        u, v = np.delete(a, j, axis=0), np.delete(b, j, axis=0)
        for t in (u, v):
            t[:, q] = st.zscore(t[:, keys.get_loc("PF004")]) + st.zscore(
                t[:, keys.get_loc("PF011")]
            )
        jack.append(cor(v[:, [q]], v) - cor(u[:, [q]], u))
    se = np.std(jack, axis=0) * np.sqrt(n - 1)
    for j, h in enumerate(keys):
        t = dict(
            project=k,
            visit=visit,
            n=n,
            program=f.loc[h, "name"] if h in f.index else "Joint IFN and S100",
            key=h,
        )
        co.append(
            dict(**t, r=r[j], lo=interval(r[j], n)[0], hi=interval(r[j], n)[1], p=pval(r[j], n))
        )
        if h in ("joint", "PF004", "PF011"):
            continue
        lo, hi = (y[j] - x[j]) + st.t.ppf([0.025, 0.975], n - 1) * se[j]
        out.append(
            dict(
                **t,
                blood=x[j],
                local=y[j],
                delta=y[j] - x[j],
                lo=lo,
                hi=hi,
                p=2 * st.t.sf(abs(y[j] - x[j]) / se[j], n - 1),
            )
        )


base = {"148871": "SCREENING", "148877": "D-07", "14509": "0"}
co = []
out = []
D = {}
visits = []
for (k, t), (b, l) in data.items():
    x = scores(b)
    y = scores(l)
    D[k, t] = x, y
    assert x.index.equals(y.index)
    testcov(k, t, x, y)
    for h, genes in G.items():
        common = sorted(set(genes) & set(b) & set(l))
        if h in x and h in y:
            visits.append(
                dict(
                    project=k,
                    visit=t,
                    key=h,
                    members=len(genes),
                    shared=len(common),
                    genes="|".join(common),
                )
            )
pickle.dump(D, open(W / "scores.pkl", "wb"))
pd.DataFrame(visits).to_csv(W / "members.tsv", sep="\t", index=False)
for task, rows in [("coupling", out), ("tracking", co)]:
    d = pd.DataFrame(rows)
    d["baseline"] = d.visit == d.project.map(base)
    d["q"] = d.groupby("baseline").p.transform(st.false_discovery_control)
    d.to_csv(W / (task + ".tsv"), index=False, sep="\t")
    print(task)
    print(
        d.query('baseline and key in ["PF009","PF004","PF011","joint"]')
        .round(4)
        .to_string(index=False)
    )
    e = (
        d.query("baseline")
        .groupby("program")
        .agg(
            n=("project", "nunique"),
            positive=("r" if task == "tracking" else "delta", lambda x: int((x > 0).sum())),
            pmax=("p", "max"),
        )
    )
    e = e[e.n == 3].sort_values("pmax")
    e["q"] = st.false_discovery_control(e.pmax)
    print(e.head(5))
    e.to_csv(W / (task + "_replication.tsv"), sep="\t")
