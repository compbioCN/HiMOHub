"""Secondary contrast of stromal and matrix remodeling RNA. Study-level tests across matched observations."""

from measure import *
import statsmodels.api as sm

series = pd.read_pickle(Q / "deltas.pkl")
clinical = pd.read_pickle(Q / "clinical.pkl")
studies = []
outcomes = []
effects = []
for k, z in series.items():
    if scope(k) not in ("Gut", "Joint"):
        continue
    x = z.Stromal - z.MMP
    studies.append(dict(**tag(k), **test(x)))
for (k, label), g in clinical.items():
    t = g.dropna(subset=["change", "Stromal", "MMP", "Tcell", "MNP"]).copy()
    t["Matrix shift"] = t.Stromal - t.MMP
    for var in ["Stromal", "MMP", "Matrix shift"]:
        for cov in [[], ["Tcell", "MNP"]]:
            y = t.change
            xx = t[[var] + cov]
            model = sm.OLS(
                (y - y.mean()) / y.std(), sm.add_constant((xx - xx.mean()) / xx.std())
            ).fit(cov_type="HC3", use_t=True)
            outcomes.append(
                dict(
                    **tag(k),
                    endpoint=label,
                    measure=var,
                    adjusted=bool(cov),
                    n=len(t),
                    beta=model.params[var],
                    lo=model.conf_int().loc[var, 0],
                    hi=model.conf_int().loc[var, 1],
                    p=model.pvalues[var],
                )
            )
u = out(studies, "matrix")
j = u[u.tissue == "Joint"]
g = u[u.tissue == "Gut"]
for section, rows in [("Joint", j), ("Gut", g), ("Both", u)]:
    effects.append(dict(group_set=section, people=rows.n.sum(), **test(rows.beta)))
effects.append(dict(group_set="Joint minus gut", people=u.n.sum(), **diff(j.beta, g.beta)))
print(out(effects, "matrix_pool").round(5).to_string(index=False))
z = out(outcomes, "matrix_activity", "adjusted")
print(z[z.q < 0.05].round(4).to_string(index=False))
