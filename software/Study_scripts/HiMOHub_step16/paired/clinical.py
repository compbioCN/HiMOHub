import pandas as pd, pickle, numpy as np
from scipy import stats
from pathlib import Path

W = Path(__file__).resolve().parent
D = pickle.load(open(W / "scores.pkl", "rb"))
_, P, *_ = pickle.load(open(W.parents[1] / "HiMOHub_step14/response/paired14.pkl", "rb"))


def pasi(t):
    return pd.concat([P[d, "skin", t] for d in ("adalimumab", "ustekinumab")])


arm = np.array([int(i in P["adalimumab", "skin", 0].index) for i in pasi(0).index])


def proj(x):
    return np.eye(len(x)) - x @ np.linalg.pinv(x)


def assoc(a, b, f):
    x = f @ a
    y = f @ b
    r = x @ y / np.sqrt((x @ x) * (y @ y))
    df = round(np.trace(f)) - 1
    return r, 2 * stats.t.sf(abs(r) * np.sqrt(df / (1 - r**2)), df)


rows = []
for loc in [0, 1]:
    base, early, late = [D["14509", str(t)][loc] for t in (0, 1, 12)]
    assert all(a.index.equals(pasi(t).index) for t, a in zip([0, 1, 12], [base, early, late]))
    for g in base:
        if g == "joint":
            continue
        for t, tab in [("baseline", None), ("week 1", early), ("week 12", late)]:
            x = [np.ones(len(base)), arm]
            if tab is None:
                b = base[g]
                y = pasi(0)
            else:
                b = tab[g] - base[g]
                y = pasi(12) - pasi(0)
                x.extend([pasi(0), base[g]])
            r, p = assoc(b, y, proj(np.column_stack(x)))
            rows.append(dict(assay=["Blood", "Skin"][loc], program=g, time=t, r=r, p=p, n=len(b)))
s = pd.DataFrame(rows)
s["q"] = stats.false_discovery_control(s.p)
s["name"] = s.program.map(
    pd.read_table(W.parents[1] / "HiMOHub_step14/atlas13/names.tsv").set_index("signature").name
)
s.to_csv(W / "pasi.tsv", sep="\t", index=False)
print(s.nsmallest(10, "p").round(4).to_string(index=False))
