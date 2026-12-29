"""Match cell count and UMI depth within each cluster and paired anatomical site."""

from test import *


def read(n):
    return pd.read_table(O / ("State24_" + n + ".tsv"))


d = read("divergence")
k = read("genes").query('study==282122 and panel=="Target"')
m = pd.read_pickle(V / "cells23/private/282122.pkl")
z = m[m.arm == "case"][
    ["unit", "cluster", "depth", "donor", "site", "treatment", "inflammation"]
].copy()
assert len(z) == m.arm.eq("case").sum()
g = sorted(set("|".join(k.genes).split("|")))
rn = (P / "genes.txt").read_text().splitlines()
ix = pd.Index(rn).get_indexer(g)
assert np.all(ix >= 0)
refs = np.load(S / "release/analysis_rows.npy", mmap_mode="r")
assert len(refs) == 23031807
ids = units[units.project.eq("GEO/GSE282122")]
ca = np.load(P / "data/68/cell.npz")
assert np.array_equal(ca["row"], np.concatenate([refs[a:b] for a, b in zip(ids.a, ids.b)]))
assert np.array_equal(m.unit.values, ca["unit"])


def extract(r):
    unit = S / "core/units" / r.unit
    sl = np.load(unit / "final.npy")[refs[r.a : r.b] - r.start]
    x = sp.load_npz(S / r.matrix).tocsr()[sl]
    mp = np.load(unit / "genes.npy")
    mapping = pd.Index(ix).get_indexer(mp)
    i = np.where(mapping >= 0)[0]
    mat = x @ sp.csr_matrix((np.ones(len(i)), (i, mapping[i])), shape=(x.shape[1], len(ix)))
    return mat.toarray().astype("int32")


with ThreadPoolExecutor(3) as pool:
    x = pd.DataFrame(np.vstack(list(pool.map(extract, ids.itertuples()))), columns=g)
shared = x.columns.intersection(m.columns)
np.testing.assert_array_equal(m[shared], x[shared])
z = z.join(x)
z.to_pickle(Q / "cells.pkl")
summary = z.groupby(["unit", "cluster"], observed=True)[g].sum()
test0 = pd.read_pickle(Q / "282122.pkl")[0].set_index(["unit", "cluster"])
np.testing.assert_array_equal(summary, test0.loc[summary.index, g])
rng = np.random.default_rng(234)
nrep = 200


def paired_delta(a, b):
    n = min(len(a), len(b))

    def sample(x):
        if n == len(x):
            return np.tile(x.sum(0), (nrep, 1))
        idx = np.array([rng.choice(len(x), n, replace=False) for _ in range(nrep)])
        return x[idx].sum(1)

    a = sample(a)
    b = sample(b)
    lim = np.minimum(a[:, -1], b[:, -1])

    def thin(y):
        full = y[:, -1].copy()
        draw = lim.copy()
        out = []
        for c in y[:, :-1].T:
            selected = rng.hypergeometric(c, full - c, draw)
            full -= c
            draw -= selected
            out.append(selected)
        return np.log2(1 + np.array(out) * 1e6 / lim).mean(axis=1)

    return thin(b) - thin(a)


rows = []
res = {}
target = []
for j, df in k.groupby("cluster"):
    seq = {r.score: r.genes.split("|") for r in df.itertuples()}
    marker = sorted(set(sum(seq.values(), [])))
    sub = z[z.cluster.eq(j)]
    bykey = {
        u: a[marker + ["depth"]].to_numpy("int64") for u, a in sub.groupby("unit") if len(a) >= 20
    }
    pa = (
        sub.drop_duplicates("unit")
        .set_index("unit")
        .loc[list(bykey), ["donor", "site", "treatment", "inflammation"]]
        .astype(str)
        .reset_index()
    )
    pa = pa[pa.treatment == "Pre"].merge(
        pa[pa.treatment == "Post"], on=["donor", "site"], suffixes=("", "_end"), validate="1:1"
    )
    pa["history"] = pa.inflammation.str[0] + pa.inflammation_end.str[0]
    pa = pa[pa.history.isin(["IN", "II", "NN"])].copy()
    diagnoses = pd.read_pickle(Q / "282122.pkl")[1]
    pa["diagnosis"] = pa.unit.map(diagnoses.diagnosis)
    x = pd.DataFrame(
        [paired_delta(bykey[u], bykey[v]) for u, v in zip(pa.unit, pa.unit_end)],
        columns=marker,
        index=pa.index,
    )
    for a, gs in seq.items():
        pa[a] = x[gs].mean(axis=1)
    a = pa[pa.history.eq("IN")].groupby("donor")[list(seq)].mean()
    for gene, v in a.items():
        target.append(
            [j, gene, len(v), *paired(v), equiv(v) if gene == "Annotation markers" else np.nan]
        )
    res[j] = pa
    for v in d[d.cluster == j].itertuples():
        y = pa[v.first] - pa[v.second]
        person = y[pa.history == "IN"].groupby(pa.donor).mean()
        rows.append([j, v.first, v.second, "Change", len(person), *paired(person)])
        for ref in ["II", "NN"]:
            z0 = pa[pa.history.isin(["IN", ref])]
            if z0[z0.history.eq(ref)].donor.nunique() < 6:
                continue
            rows.append(
                [
                    j,
                    v.first,
                    v.second,
                    "IN vs " + ref,
                    z0.donor.nunique(),
                    *adjusted(z0, y.loc[z0.index]),
                ]
            )
pd.to_pickle(res, Q / "matched.pkl")
A = pd.DataFrame(rows, columns="cluster first second comparison people beta lo hi p".split())
A["q"] = A.groupby("comparison").p.transform(bh)
save(A, "matched")
B = pd.DataFrame(target, columns="cluster score people beta lo hi p p_equiv".split())
B["q"] = bh(B.p)
B["q_equiv"] = bh(B.p_equiv)
save(B, "matched_changes")
print(A.query("q<.05").round(4).to_string(index=False))
print(B[B.q_equiv.lt(0.05)].to_string(index=False))
