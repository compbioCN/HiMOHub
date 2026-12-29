from pathlib import Path
import numpy as np, pandas as pd, pickle
from scipy import stats as st

W = Path(__file__).resolve().parent
S = pickle.load(open(W / "scores.pkl", "rb"))
D = pickle.load(open(W / "inputs.pkl", "rb"))
sets = [
    ["CD3D", "CD3E", "CD3G", "TRBC1", "TRBC2", "CD2", "CD247", "CD7"],
    ["GZMA", "GZMB", "GZMH", "PRF1", "GNLY", "CCL5", "NKG7"],
]


def res(x, y):
    return x - y * (x @ y) / (y @ y)


def calc(X):
    z = lambda v: (v - v.mean(axis=0)) / v.std(axis=0)
    i, s, t, e = z(X).T
    combined = z(i + s)

    def corr(a, b):
        return np.mean(z(a) * z(b))

    return np.array(
        [
            corr(combined, t),
            corr(combined, e),
            corr(res(combined, t), res(e, t)),
            corr(i, t),
            corr(s, t),
            corr(res(i, s), res(t, s)),
            corr(res(s, i), res(t, i)),
        ]
    )


details = []
points = {}
rows = []
for (k, visit), z in D.items():
    X = []
    for assay, (m, sc) in enumerate(zip(z, S[k, visit])):
        g = [sorted(set(m) & set(s)) for s in sets]
        assert min(map(len, g)) >= 4
        details.append([k, visit, assay, *["|".join(a) for a in g]])
        X.append(np.column_stack([sc.PF004, sc.PF011, *[m[a].mean(axis=1) for a in g]]))
    n = len(X[0])
    h = np.stack([calc(x) for x in X])
    delta = h[1] - h[0]
    jk = np.stack(
        [calc(np.delete(X[1], j, axis=0)) - calc(np.delete(X[0], j, axis=0)) for j in range(n)]
    )
    se = np.std(jk, axis=0) * np.sqrt(n - 1)
    lb, ub = delta + st.t.ppf([0.025, 0.975], n - 1)[:, None] * se
    pv = st.t.sf(abs(delta / se), n - 1) * 2
    for j, name in enumerate(
        [
            "T lineage",
            "Effector",
            "Effector | T",
            "IFN vs T",
            "S100 vs T",
            "IFN vs T | S100",
            "S100 vs T | IFN",
        ]
    ):
        rows.append(
            dict(
                project=k,
                visit=visit,
                n=n,
                baseline=visit in ["0", "D-07", "SCREENING"],
                name=name,
                blood=h[0, j],
                local=h[1, j],
                delta=delta[j],
                lo=lb[j],
                hi=ub[j],
                p=pv[j],
            )
        )
    points[k, visit] = X
df = pd.DataFrame(rows)
df["q"] = df.groupby("baseline").p.transform(st.false_discovery_control)
df.to_csv(W / "conditional.tsv", sep="\t", index=False)
pd.DataFrame(details, columns=["project", "visit", "local", "lineage", "effector"]).to_csv(
    W / "markers.tsv", sep="\t", index=False
)
print(
    df[df.baseline][["project", "name", "blood", "local", "delta", "q"]]
    .round(3)
    .to_string(index=False)
)
pickle.dump(points, open(W / "conditional_points.pkl", "wb"))
