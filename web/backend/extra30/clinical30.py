"""Vectorized one-predictor Cox score, Efron ties. Only aggregate values leave this offline build."""

import numpy as np, pandas as pd, json, os
from pathlib import Path
from scipy.stats import chi2, norm, false_discovery_control
from statsmodels.duration.hazard_regression import PHReg

H = Path(__file__).resolve().parent
os.umask(0o077)
x, m = pd.read_pickle(H.parents[1] / "cellular_landscape/core23/private/study.pkl")["169360"]
a = pd.DataFrame(
    [dict(u.split(": ", 1) for u in json.loads(l) if ": " in u) for l in m.characteristics_json],
    index=m.index,
)
a = a[a["remission status"].isin(["Relapsed", "Non-relapsed"])]
assert m.loc[a.index, "title"].is_unique
event = a["remission status"].eq("Relapsed").to_numpy()
time = a["remission duration"].astype(float).to_numpy()
assert len(time) == 19 and event.sum() == 9 and np.min(time) > 0
names = [s.upper() for s in x.columns]
assert len(set(names)) == len(names) == 6591
X = x.loc[a.index].to_numpy("d")
assert np.isfinite(X).all()
std = X.std(axis=0)
Z = (X - X.mean(axis=0)) / np.where(std > 0, std, 1)
y = Z[:, [names.index(g) for g in ["S100A8", "S100A9"]]].mean(axis=1)
Z = np.column_stack([Z, (y - y.mean()) / y.std()])
Y = X > np.median(X, axis=0)[None, :]
from survival_core import cox, logrank, km

b, se, p, q, ok = cox(Z, time, event, control=True)
lp, lq, lok = logrank(Y, time, event)
for g in ["S100A8", "S100A9", None]:
    j = names.index(g) if g else -1
    fit = PHReg(time, Z[:, j, None], status=event.astype(int), ties="efron").fit(disp=0)
    assert np.allclose(
        [b[j], se[j], p[j]], [fit.params[0], fit.bse[0], fit.pvalues[0]], rtol=1.0e-6
    )
assert np.isclose(np.exp(b[-1]), 1.029236671)
out = {}
for j, g in enumerate(names):
    v = dict(gene=g, median=float(np.median(X[:, j])), cox=None, km=None)
    if ok[j]:
        h, l, r = np.exp([b[j], b[j] - norm.ppf(0.975) * se[j], b[j] + norm.ppf(0.975) * se[j]])
        v["cox"] = dict(hr=h, low=l, high=r, p=p[j], q=q[j])
    if lok[j]:
        v["km"] = dict(
            p=lp[j], q=lq[j], lower=km(~Y[:, j], time, event), upper=km(Y[:, j], time, event)
        )
    out[g] = v
r = dict(
    study="GSE169360",
    people=19,
    events=9,
    cox_tests=int(ok[:-1].sum()),
    km_tests=int(lok.sum()),
    genes=len(out),
)
print(r, np.nanmin(q), np.nanmin(lq))
(H / "data5/clinical.json").write_text(
    json.dumps({**r, "results": out}, allow_nan=False, separators=(",", ":"))
)
