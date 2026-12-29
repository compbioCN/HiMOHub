"""Frozen regional prediction using subject-level bootstrap of independent test cohort."""

from pathlib import Path
import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy.special import expit

D = Path(__file__).resolve().parent
H = D.parents[1] / "holdout_studies/holdout/data"
F = D.parent / "follow/private"
P = D / "public"
N = 25000
SEED = 282122


def baseline(t):
    t = t[["who", "site", "active", "Local"]].copy().drop_duplicates(["who", "site"], keep=False)
    assert t.notna().all().all() and t.active.isin([0, 1]).all()
    h = t.groupby("who")
    k = h.Local.transform("size")
    t["relative"] = (h.Local.rank(method="average") - 1) / (k - 1) - 0.5
    t["extent"] = h.active.transform("mean")
    v = t.groupby(["who", "active"]).relative.mean().unstack()
    t["gap"] = t.who.map(v[1] - v[0])
    return t[k >= 2].copy()


def paired(b, y):
    t = b.merge(y[["who", "site", "later"]], on=["who", "site"], validate="1:1")
    t = t[t.groupby("who").site.transform("size") >= 2].copy()
    assert t.later.isin([0, 1]).all()
    t["weight"] = 1 / t.groupby("who").site.transform("size")
    return t


def train_data():
    b = pd.read_pickle(H / "cd.pkl")[0].xs(0, level="week").reset_index()
    b = baseline(b)
    for week in (6, 22):
        u = pd.read_pickle(H / f"segments{week}.pkl")
        t = paired(b, u.rename(columns={"active_after": "later"}))
        v = t.merge(u, on=["who", "site"], validate="1:1")
        assert (v.active_base == v.active).all() and np.allclose(v.Local, v.Local_base)
        yield week, t


def external_data():
    t = pd.read_pickle(F / "gut.pkl").rename(columns={"donor": "who", "f": "active"})
    b = baseline(t[t.treatment == "Pre"])
    y = t[t.treatment == "Post"].rename(columns={"active": "later"})
    tt = paired(b, y)
    assert len(tt) == 81 and tt.who.nunique() == 27
    return tt


def persistent(t):
    j = (
        t[t.active.eq(1) & t.gap.notna()]
        .groupby("who")
        .agg(
            later=("later", "mean"),
            extent=("extent", "first"),
            gap=("gap", "first"),
            segments=("site", "size"),
        )
        .reset_index()
    )
    j["weight"] = 1.0
    return j


def design(t, keys):
    return np.column_stack([np.ones(len(t)), t[keys].values])


def fit(t, features):
    fit = sm.GLM(
        t.later.to_numpy(),
        design(t, features),
        family=sm.families.Binomial(),
        freq_weights=t.weight.to_numpy(),
    ).fit()
    assert fit.converged and np.isfinite(fit.params).all()
    return fit.params


def resample(t):
    idx = pd.factorize(t.who, sort=True)[0]
    n = 1 + idx.max()
    weights = np.random.default_rng(SEED).multinomial(n, np.full(n, 1 / n), size=N)
    return np.vstack((np.ones(n), weights))[:, idx] * t.weight.to_numpy()


def auc(w, y, s):
    # Person-weighted Mann-Whitney probability. A score tie contributes 1/2.
    a, b = s[y == 1], s[y == 0]
    d = a[:, None] - b[None, :]
    u, v = w[:, y == 1], w[:, y == 0]
    num = ((u @ ((d > 0) + 0.5 * (d == 0))) * v).sum(1)
    den = u.sum(1) * v.sum(1)
    return np.divide(num, den, out=np.full_like(den, np.nan), where=den > 0)


def score(t, pred, person):
    w = resample(t)
    y = t.later.to_numpy()
    for k in ["MSE", "MAE"] if person else ["AUROC", "Brier"]:
        measures = []
        for s in pred:
            if k == "AUROC":
                val = auc(w, y, s)
            else:
                val = (w @ (abs(s - y) ** (1 if k == "MAE" else 2))) / w.sum(1)
            measures.append(val)
        a, b = measures
        delta = b - a if k == "AUROC" else a - b
        stats = dict(metric=k, valid=int(np.isfinite(delta[1:]).sum()))
        for lab, val in [("base", a), ("plus_RNA", b), ("gain", delta)]:
            stats[lab] = val[0]
            stats[lab + "_lo"], stats[lab + "_hi"] = np.nanquantile(val[1:], [0.025, 0.975])
        yield stats


fits = []
frozen = {}
for week, t in train_data():
    for person, data, keys in [
        (False, t, ["active", "relative"]),
        (True, persistent(t), ["extent", "gap"]),
    ]:
        for j in (1, 2):
            f = keys[:j]
            c = fit(data, f)
            frozen[week, person, j] = (f, c)
            fits.append(
                dict(
                    training="GSE100833",
                    week=week,
                    target="Persistence" if person else "Segment",
                    n=data.who.nunique(),
                    sites=int(data.segments.sum()) if person else len(data),
                    baseline=f[0],
                    added=f[1] if j == 2 else "None",
                    intercept=c[0],
                    beta_base=c[1],
                    beta_added=c[2] if j == 2 else 0.0,
                )
            )
# Only after all training coefficients are frozen are test data read.
test = external_data()
tables = {False: [], True: []}
for week in (6, 22):
    for person, t in [(False, test), (True, persistent(test))]:
        vals = []
        for j in (1, 2):
            keys, c = frozen[week, person, j]
            vals.append(expit(design(t, keys) @ c))
        for stats in score(t, vals, person):
            tables[person].append(
                dict(
                    training="GSE100833",
                    week=week,
                    test="GSE282122",
                    n=t.who.nunique(),
                    sites=int(t.segments.sum()) if person else len(t),
                    later=int(np.rint((t.later * t.segments).sum() if person else t.later.sum())),
                    **stats,
                )
            )
for key, rows in [
    ("Locked_models", fits),
    ("Transfer_performance", tables[False]),
    ("Persistence", tables[True]),
]:
    df = pd.DataFrame(rows)
    assert df.notna().all().all()
    print(df.round(5).to_string(index=False))
    df.to_csv(P / (key + ".tsv"), sep="\t", index=False, float_format="%.12g")
