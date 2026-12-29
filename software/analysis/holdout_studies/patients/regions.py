from query import *
import statsmodels.api as sm
from scipy import stats as st
from itertools import combinations

a, v = pd.read_pickle(D / "patients.pkl")
base = ["age", "female", "ileal", "resected", "Berlin"]
from utilities import save, fit

u = hist.merge(blood, on=keys)
u = u[u.injury.between(0, 1)].merge(participants[["pid", "dataset"]], on="pid")
u["female"] = u.sex.eq("female").astype(float)
u["age"] = pd.to_datetime(u.visit).dt.year - u.birth_year
u["ileal"] = u.tissue.str.startswith("ileum") * 1
u["resected"] = u.proc.eq("resection") * 1
u["Berlin"] = u.dataset.str.endswith("berlin") * 1
u["uc"] = u.dx.eq("UC") * 1
u["all"] = u.pid.isin(a.pid)
u["b"] = u.CXCL9
for dx, g in a.groupby("dx"):
    i = u.dx == dx
    u.loc[i, "b"] = ((u.loc[i, four] - g[four].mean()) / g[four].std(ddof=0)).mean(axis=1) / z(
        g[four]
    ).mean(axis=1).std(ddof=0)
k = keys + ["proc"]
g = u.groupby(k).injury.agg(["min", "max", "mean", "size"]).reset_index()
r = u.groupby(k).ileal.mean().rename("fraction").reset_index()
g = g.merge(r, on=k).merge(u.drop_duplicates(k), on=k)
g = g[g["size"] >= 2].sort_values(["pid", "visit", "proc"]).drop_duplicates("pid")
g.to_pickle(D / "regional.pkl")
g["range"] = g["max"] - g["min"]
print(g.groupby(["dx", "proc"]).size())
rows = []
for dx, t in [("Both", g), *g.groupby("dx")]:
    c = ["age", "female", "Berlin", "resected", "fraction", "size"] + (
        ["uc"] if dx == "Both" else []
    )
    for m, vars in [
        ("Mean", ["mean"]),
        ("Peak", ["max"]),
        ("Breadth", ["max", "range"]),
        ("MinMax", ["max", "min"]),
    ]:
        for x in vars:
            r = fit(t, "b", x, c + [j for j in vars if j != x], True, True)
            if r:
                rows.append(dict(diagnosis=dx, model=m, term=x, **r))
print(save(rows, "Regional_extent").round(4).to_string(index=False))
print(pd.crosstab(g.dx, g["all"]))
p = pd.read_table(O / "Protein_screen.tsv")
t = (
    p.query('group=="All" and diagnosis=="Both"')
    .pivot(index="protein", columns="dataset", values=["beta", "p"])
    .dropna()
)
w = pd.DataFrame(
    dict(
        marker=t.index,
        tissue=t.beta.Paired,
        histology=t.beta.Holdout,
        p=np.where(t.beta.prod(axis=1) > 0, t.p.max(axis=1), 1),
    )
)
save(w, "Serum_agreement")
print(a.groupby("dx").duration.describe())
