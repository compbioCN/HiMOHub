from core import *

sets = pd.read_pickle(Q / "skin_scored.pkl")
rng = np.random.default_rng(8239)
# Predict which of two same-study, same-arm patients has higher later lesion scores. All four scores preassigned.
tables = []
summaries = []
for endpoint in ["Local", "Joint", "Keratin"]:
    ag = []
    for k, d in sets.items():
        n = len(d)
        y = d["F" + endpoint].values
        i, j = np.triu_indices(n, k=1)
        tr = d.treatment_raw.to_numpy()
        keep = tr[i] == tr[j]
        i = i[keep]
        j = j[keep]
        yp = np.array([x for x in range(n)])
        sh = np.tile(yp, (10000, 1))
        for arm in np.unique(tr):
            ix = yp[tr == arm]
            sh[:, ix] = ix[rng.random((10000, len(ix))).argsort(axis=1)]
        sign = np.sign(y[sh[:, i]] - y[sh[:, j]])
        x = d[["mu", "gap", "LLocal", "RLocal"]].values
        c = np.sign(x[i] - x[j])
        actual = np.sign(y[i] - y[j]) @ c / len(i) / 2 + 0.5
        null = sign @ c / len(i) / 2 + 0.5
        ag.append((actual, null))
        for z, key in enumerate(["Mean", "Gap", "Lesion", "Reference"]):
            tables.append(
                dict(
                    study="GSE" + k,
                    outcome=endpoint,
                    predictor=key,
                    n=n,
                    pairs=len(i),
                    concordance=actual[z],
                    p=(1 + (abs(null[:, z] - 0.5) >= abs(actual[z] - 0.5) - 1e-10).sum()) / 10001,
                )
            )
    a = np.mean([v for v, _ in ag], axis=0)
    b = np.mean([v for _, v in ag], axis=0)
    for z, key in enumerate(["Mean", "Gap", "Lesion", "Reference"]):
        summaries.append(
            dict(
                outcome=endpoint,
                predictor=key,
                studies=len(ag),
                concordance=a[z],
                p=(1 + (abs(b[:, z] - 0.5) >= abs(a[z] - 0.5) - 1e-10).sum()) / 10001,
            )
        )
save(tables, "forecast_by_trial")
print(save(summaries, "arm_concordance").round(4))
