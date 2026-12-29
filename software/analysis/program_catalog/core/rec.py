from info import *
import sqlite3
from scipy.stats import false_discovery_control as bh


def anchor(m):
    m = m[(m.cluster != "Total")].copy()
    m["disease"] = m.dx.map(read(D / "diseases.tsv").set_index("disease_id").label)
    m["small"] = m[["case", "ref"]].min(axis=1)
    m = m.sort_values(["small", "n", "p", "dx"], ascending=[False, False, True, True])
    ids = []
    dx = set()
    bl = set()
    for r in m.itertuples():
        a = (r.modality, r.cluster, r.dx)
        b = (r.modality, r.cluster, r.block)
        if a not in dx and b not in bl:
            ids.append(r.id)
            dx.add(a)
            bl.add(b)
    return m[m.id.isin(ids)]


def test(x, k=2):
    rows = []
    for (mod, cl), m in x.groupby(["modality", "cluster"]):
        if len(m) < k:
            continue
        A = g[g.id.isin(m.id)].pivot(index="gene", columns="id", values="pvalue")
        E = g[g.id.isin(m.id)].pivot(index="gene", columns="id", values="logFC")
        n = A.count(axis=1)
        mask = n >= k
        E = E[mask]
        n = n[mask]
        A = A[mask]
        gneg = A.copy()
        A = (A / 2).where(E > 0, 1 - A / 2)
        for sign, v in [(1, A), (-1, (gneg / 2).where(E < 0, 1 - gneg / 2))]:
            p = (n - k + 1) * np.sort(v.to_numpy(), axis=1)[:, k - 1]
            med = E.median(axis=1)
            out = pd.DataFrame(
                dict(
                    cluster=cl,
                    modality=mod,
                    sign=sign,
                    tests=n,
                    median=med,
                    agree=(E * sign > 0).sum(axis=1),
                    p=p.clip(0, 1),
                )
            )
            rows.append(out.reset_index())
    r = pd.concat(rows)
    r["adj"] = bh(r.p)
    return r.sort_values("adj")


if __name__ == "__main__":
    m = anchor(read(D / "models.tsv"))
    save(m, "anchors.tsv")
    with sqlite3.connect(f"file:{D}/genome.sqlite?mode=ro", uri=True) as conn:
        g = pd.read_sql("select * from de", conn)
    for k in [2, 3]:
        r = test(m, k)
        save(r, f"recur{k}.tsv.gz")
        h = r[r.adj < 0.05]
        print(k, len(r), len(h), h.gene.nunique(), h.cluster.value_counts().to_dict())
        print(h.head(15).to_string(index=False))
        q = g.merge(m, on="id").merge(h[["gene", "cluster", "modality", "adj", "sign"]])
        save(q, f"hits{k}.tsv.gz")
