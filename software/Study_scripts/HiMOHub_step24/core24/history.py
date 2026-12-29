from course import *
from itertools import product

d = pd.read_pickle(Q / "follow.pkl").dropna(subset=["prior"]).copy()
d["event"] *= 100
d[["ind", "maint"]] = d[["ind", "maint"]].fillna(0.0)
out = []
for group, e in [
    ("All", d),
    ("Drug trials", d[d.study != "GSE139179"]),
    ("Additional studies", d[d.study != "GSE100833"]),
]:
    for term in ["History", *panels, *diffs]:
        X = sm.add_constant(
            pd.get_dummies(
                e[["study", "ileum", "ind", "maint", "prior"]], drop_first=True, dtype=float
            )
        )
        if term != "History":
            X["marker"] = e[term]
        assert np.linalg.matrix_rank(X) == X.shape[1]
        r = sm.WLS(e.event, X, weights=1 / e.groupby("key").event.transform("size")).fit(
            cov_type="cluster", cov_kwds={"groups": e.key}, use_t=True
        )
        for field in ["prior"] + (["marker"] if term != "History" else []):
            out.append(
                [
                    group,
                    term,
                    field,
                    len(e),
                    e.key.nunique(),
                    r.params[field],
                    *r.conf_int().loc[field],
                    r.pvalues[field],
                ]
            )
t = pd.DataFrame(out, columns="scope term feature sites people beta lo hi p".split())
t["family"] = np.where(t.term.eq("History"), "History", t.scope + " " + t.feature)
print(
    save(t, "tx_history", ["family"])
    .query('term=="History" or (feature=="marker" and q<.05)')
    .round(4)
    .to_string(index=False)
)
v = d.groupby(["key", "prior"]).event.mean().unstack().dropna()
y = (v[1] - v[0]).values
p = (abs(np.array(list(product([1, -1], repeat=len(y)))) @ y) >= abs(y.sum()) - 1e-8).mean()
r = dict(
    people=len(y),
    higher=int((y > 0).sum()),
    lower=int((y < 0).sum()),
    tied=int((y == 0).sum()),
    beta=y.mean(),
    p=p,
)
print(r)
pd.DataFrame([r]).to_csv(P / "Course24_within.tsv", index=False, sep="\t")
