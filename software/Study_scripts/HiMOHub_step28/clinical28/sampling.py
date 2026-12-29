"""Post hoc, all possible one-biopsy draws. Inference over participants, not pairs of biopsies."""

import pandas as pd, numpy as np
from pathlib import Path
from scipy import stats

D = Path(__file__).resolve().parent
sc = pd.read_pickle(D / "private/models.pkl")["Full"][0]
t = sc.dropna(subset=["nancy", "Blood", "Marker"])
p = t.groupby("pid").agg(
    blood=("Blood", "first"),
    dx=("dx", "first"),
    rem=("endoremiss", "first"),
    grade=("nancy", "max"),
    count=("Marker", "size"),
    peak=("Marker", "max"),
    fraction=("nancy", lambda a: a.ge(2).mean()),
)
assert len(p) == 472 and p.rem.eq(1).sum() == 131


def kernel(a, b):
    return (np.sign(a[:, None] - b[None, :]) + 1) / 2


rows = []
for scope, r in [("All", p), ("Remission", p[p.rem == 1])]:
    for name, u in [
        ("IBD", r),
        ("UC", r[r.dx == "UC"]),
        ("CD", r[r.dx == "CD"]),
        ("Multiple biopsies", r[r["count"] > 1]),
    ]:
        yes, no = u[u.grade >= 2], u[u.grade < 2]

        def ids(q):
            z = t[t.pid.isin(q.index)]
            i = q.index.get_indexer(z.pid)
            assert np.all(i >= 0)
            return z.Marker.to_numpy(), np.eye(len(q))[i] / q["count"].to_numpy()

        a, ac = ids(yes)
        b, bc = ids(no)
        k1 = ac.T @ kernel(a, b) @ bc
        ks = [
            k1,
            kernel(yes.peak.values, no.peak.values),
            kernel(yes.blood.values, no.blood.values),
        ]
        assert np.isclose(
            k1.mean(), np.average(kernel(a, b), weights=ac.sum(1)[:, None] * bc.sum(1))
        )
        for j, l in [(0, 2), (1, 0), (1, 2)]:
            v = ks[j] - ks[l]
            mn = v.mean()
            se = (v.mean(0).var(ddof=1) / len(no) + v.mean(1).var(ddof=1) / len(yes)) ** 0.5
            q = stats.norm.ppf(0.975) * se
            rows.append(
                [
                    scope,
                    name,
                    len(u),
                    len(yes),
                    u["count"].sum(),
                    yes.fraction.mean(),
                    *map(np.mean, ks),
                    ["One", "Peak"][j],
                    ["One", "Peak", "Blood"][l],
                    mn,
                    mn - q,
                    mn + q,
                    2 * stats.norm.sf(abs(mn / se)),
                ]
            )
d = pd.DataFrame(
    rows,
    columns="scope group people active biopsies active_fraction one peak blood score comparator difference lo hi p".split(),
)
d["q"] = stats.false_discovery_control(d.p)
print(d.query('scope=="Remission"').round(5).to_string(index=False))
d.to_csv(D / "public/Clinical28_sampling.tsv", sep="\t", index=False, float_format="%.11g")

# Equal biopsy budgets for each participant. The patient label stays fixed.
rows = []
for scope, r in [("All", p), ("Remission", p[p.rem == 1])]:
    for name, u in [("IBD", r), ("UC", r[r.dx == "UC"]), ("CD", r[r.dx == "CD"])]:
        u = u[u["count"] >= 2]
        yes, no = u[u.grade >= 2], u[u.grade < 2]

        def selects(q):
            z = t[t.pid.isin(q.index)].sort_values("Marker")
            i = q.index.get_indexer(z.pid)
            n = q["count"].to_numpy()
            ac = np.eye(len(q))[i] / n
            bc = ac * z.groupby("pid").cumcount().to_numpy()[:, None] * 2 / (n - 1)
            np.testing.assert_allclose(bc.sum(0), 1.0)
            return z.Marker.to_numpy(), ac, bc

        a, ac, ac2 = selects(yes)
        b, bc, bc2 = selects(no)
        h = kernel(a, b)
        one = ac.T @ h @ bc
        two = ac2.T @ h @ bc2
        blood = kernel(yes.blood.values, no.blood.values)
        k = yes.fraction * yes["count"]
        n = yes["count"]
        for left, right, L, R in [(two, one, "Two", "One"), (two, blood, "Two", "Blood")]:
            diff = left - right
            mu = diff.mean()
            se = (diff.mean(0).var(ddof=1) / len(no) + diff.mean(1).var(ddof=1) / len(yes)) ** 0.5
            margin = stats.norm.ppf(0.975) * se
            rows.append(
                [
                    scope,
                    name,
                    len(u),
                    len(yes),
                    yes.fraction.mean(),
                    (1 - (n - k) * (n - k - 1) / n / (n - 1)).mean(),
                    one.mean(),
                    two.mean(),
                    blood.mean(),
                    L,
                    R,
                    mu,
                    mu - margin,
                    mu + margin,
                    2 * stats.norm.sf(abs(mu / se)),
                ]
            )
w = pd.DataFrame(
    rows,
    columns="scope group people active hit_one hit_two one two blood score comparator difference lo hi p".split(),
)
w["q"] = stats.false_discovery_control(w.p)
print(w.round(4).to_string(index=False))
w.to_csv(D / "public/Clinical28_budget.tsv", sep="\t", index=False, float_format="%.11g")
