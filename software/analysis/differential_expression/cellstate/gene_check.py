"""Verify all cell-state marker trajectories against independent per-project sparse query code."""

from common import *
import service, sys, pandas as pd, multiprocessing as mp

sys.path.insert(0, str(P.parent))
from perstudy import service as ps

assert service.gi == ps._GENEMAP
assert np.array_equal(genes, ps._GENES)
assert all(gi[k] == ps._GENEMAP[k.upper()] == j for j, k in enumerate(genes))


def check(i):
    summary = service.query(dict(id=i))
    r = []
    folder = P / "data" / str(i)
    # Confirm one TF's complete target set against all input profile averages.
    fac = read = service.read(DATA / str(i) / "tf.json")["network"]
    err = 0
    if len(fac):
        tf = min(fac, key=lambda j: len(j["genes"].split()))
        gn = [v[1:] for v in tf["genes"].split()]
        V = ps.values(i, [ps._GENEMAP[v.upper()] for v in gn])
        assert np.isfinite(V).all()
        with np.load(folder / "genes.npz") as z:
            mu = z["sum"][[gi[v] for v in gn]] / len(V)
            err = abs(mu - V.mean(0, dtype="d")).max()
            assert err < 0.00001, (i, err)
        del V
    for t in summary["paths"]:
        vv = [ps._GENEMAP[k.upper()] for k in t["markers"]]
        with np.load(DATA / str(i) / (t["key"] + ".npz")) as f:
            sub = ps.values(i, vv)[f["row"]]
            assert np.isfinite(sub).all()
            n0 = len(t["start_genes"])
            assert np.allclose(sub[:, :n0].mean(1), f["root_score"], atol=0.00001)
            assert np.allclose(sub[:, n0:].mean(1), f["end_score"], atol=0.00001)
            order = np.array_split(np.argsort(f["time"], kind="stable"), 10)
            m = np.array([sub[o].mean(0, dtype="d") for o in order])
        expected = service.read(DATA / str(i) / (t["key"] + ".json"))
        diff = abs(m - np.array([row["means"] for row in expected])).max()
        assert diff < 0.00015, (i, t["key"], diff)
        r.append((i, t["key"], len(vv), len(sub), diff))
    return r, err


if __name__ == "__main__":
    with mp.Pool(3) as pool:
        results = pool.map(check, range(260))
    d = pd.DataFrame(
        [row for rows, err in results for row in rows],
        columns=["id", "key", "markers", "profiles", "max_difference"],
    )
    d.to_csv(HERE / "trajectory_check.tsv", sep="\t", index=False)
    print(
        "Genes",
        len(genes),
        "Paths",
        len(d),
        "max marker difference",
        d.max_difference.max(),
        "max TF target difference",
        max(t[1] for t in results),
    )
