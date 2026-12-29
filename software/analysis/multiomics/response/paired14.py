from pathlib import Path
import pandas as pd, numpy as np, pickle
from scipy import stats

book = pd.read_table("../atlas13/names.tsv").set_index("signature")
read = lambda f: pd.read_table(f, keep_default_na=False, dtype={"disease_id": str})
m = read("models.tsv").set_index("model")
a = read("members.tsv")
resp = read("../../bulk_contrasts/therapy/response_labels.tsv")
met = read("../../discovery_cohort/design/samples.tsv")
arms = ["adalimumab", "ustekinumab"]
times = [1, 12]


def scores():
    X = {}
    P = {}
    G = {}
    U = {}
    C = {}
    Z = {}
    for j in range(18, 26):
        k = "A" + str(j)
        t = m.loc[k]
        b = a[a.model == k].copy()
        src = met[met.job == t.contrast.split("__")[0]].set_index("sample_id")
        b["unit"] = b.sid.map(src.subject)
        assert b.unit.ne("").all() and b.unit.notna().all()
        assert b.groupby("unit").pair.nunique().max() == 1
        assert set(src.loc[b.sid].arm) == {t.drug}
        x = read("work/" + k + ".joint.tsv").set_index("gene")
        assert x.index.is_unique
        assert set(x.columns) == set(b.sid)
        if j == 18:
            geneset = set(x.index)
        assert set(x.index) == geneset
        v = {}
        for g, r in book.iterrows():
            z = r.genes.split("|")
            f = x.index.intersection(z)
            C[g] = (len(f), len(z))
            U[g] = list(f)
            if len(f) >= len(z) * 0.8:
                v[g] = x.loc[f].mean()
        sc = pd.DataFrame(v).reindex(b.sid)
        assert not sc.isna().any().any()
        for label, w in [("control", 0), ("case", int(t.visit.split()[1]))]:
            z = b[b.arm == label]
            index = z.unit
            y = sc.loc[z.sid].set_axis(index).sort_index()
            gene = x.T.loc[z.sid].set_axis(index).sort_index()
            assert y.index.is_unique and len(y) == t.n
            when = (t.drug, "skin" if j < 22 else "blood", w)
            assert set(src.loc[z.sid].time) == {str(w)}
            p = src.loc[z.sid].pasi.astype(float).set_axis(index).sort_index()
            if when in X:
                pd.testing.assert_frame_equal(X[when], y)
                pd.testing.assert_series_equal(P[when], p)
            X[when] = y
            G[when] = gene
            P[when] = p
            Z[when] = list(z.sid)
    for d in arms:
        for w in [0, 1, 12]:
            pd.testing.assert_series_equal(P[d, "skin", w], P[d, "blood", w])
            for loc in ["skin", "blood"]:
                assert X[d, loc, w].index.equals(X[d, "skin", 0].index)
    assert not set(X[arms[0], "skin", 0].index).intersection(X[arms[1], "skin", 0].index)
    return X, P, G, U, C


if __name__ == "__main__":
    X, P, G, U, C = scores()
    with open("paired14.pkl", "wb") as f:
        pickle.dump((X, P, G, U, C), f)
    print(*[str(int(g[2:])) + "|" + str(C[g]) for g in X[arms[0], "skin", 0].columns])
    out = {}
    for d in arms:
        imp = 1 - P[d, "skin", 12] / P[d, "skin", 0]
        print(d, len(imp), imp.mean(), sum(imp >= 0.75))
        for w in times:
            vv = []
            for loc in ["skin", "blood"]:
                y = X[d, loc, w] - X[d, loc, 0]
                v = stats.ttest_1samp(y, 0)
                out[d[0] + str(w) + loc[0]] = y.mean()
                out["r" + d[0] + str(w) + loc[0]] = y.corrwith(imp, method="spearman")
                vv.append(y)
            u = vv[0] - vv[1]
            t = stats.ttest_1samp(u, 0)
            out[d[0] + str(w) + "d"] = u.mean()
            out[d[0] + str(w) + "p"] = t.pvalue
    b = pd.DataFrame(out)
    b.index = book.loc[b.index].short
    print(b.round(2).to_string())
