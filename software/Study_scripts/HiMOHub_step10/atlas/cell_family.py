from lib import *
from multiprocessing import get_context

base = P / "cells"
fam = df("families.tsv")
lists = [set(g.split("|")) for g in fam.genes]
w = sp.csr_matrix(np.array([[int(g in s) for s in lists] for g in genes], np.float32))
cov = (measured.astype("f") @ w).toarray()
ns = np.array(list(map(len, lists)))
classes = df(base / "programs.tsv").program.values[70:]


def make(i):
    fl = base / f"{i:03d}.h5"
    out = base / f"{i:03d}.family.npy"
    with h5py.File(fl) as h:
        st = int(h.attrs["offset"])
        e = st + len(h["scores"])
        n = e - st
        assert np.array_equal(h["archive_row"][:], ix[st:e])
        units0 = h["measurement_id"][:]
        scores = h["scores"][:]
        qa = scores[:, 70:]
        if not out.exists():
            Y = sp.csr_matrix(
                (h["data"][:], h["indices"][:], h["indptr"][:]), shape=tuple(h.attrs["shape"])
            )
            val = cov[units0]
            X = (Y @ w).toarray() / np.maximum(val, 1)
            X[val < ns[None] * 0.8] = np.nan
            np.save(out, X)
        else:
            X = np.load(out, mmap_mode="r")
        # Dual marker signals are an audit flag, never proof of a doublet.
        a = qa >= 0.5
        support = a.sum(1)
        assigned = arr("lineage")[st:e]
        parent = np.array([list(cat("lineage")).index(k[3:]) for k in classes])
        q = pd.DataFrame(
            {
                "type": assigned,
                "modality": arr("modality")[st:e],
                "n": np.ones(n, dtype=int),
                "mixed": support >= 2,
                "mt": arr("mt")[st:e],
                "ery": a[:, -1] & (assigned != parent[-1]),
                "low": arr("subcluster_vote")[st:e] < 0.65,
                "foreign": (a & (assigned[:, None] != parent[None, :])).any(1),
            }
        )
        agg = q.groupby(["type", "modality"]).sum().reset_index()
        cl = arr("cluster")[st:e]
        V = sp.csr_matrix(
            (np.ones(len(cl)), (cl, np.arange(len(cl)))), shape=(len(cat("cluster")), len(cl))
        )
        num = V @ np.nan_to_num(X)
        den = V @ np.isfinite(X).astype("f")
        return agg, num, den, n


if __name__ == "__main__":
    write(fam[["family", "lead", "genes"]], base / "families.tsv")
    np.save(base / "family_coverage", cov)
    files = df(rel / "expression_blocks.tsv")
    stop = np.r_[0, np.cumsum(files.rows)]
    idx = [i for i in range(len(files)) if ix.searchsorted(stop[i + 1]) > ix.searchsorted(stop[i])]
    r = []
    start_wait = time.time()
    with get_context("fork").Pool(10) as pool:
        while idx:
            todo = [i for i in idx if (base / f"{i:03d}.h5").exists()]
            if not todo:
                if time.time() - start_wait > 900:
                    raise RuntimeError(idx)
                time.sleep(3)
                continue
            for v in pool.imap_unordered(make, todo, chunksize=1):
                r.append(v)
                if len(r) % 20 == 0:
                    print(len(r), flush=True)
            idx = sorted(set(idx) - set(todo))
            start_wait = time.time()
    assert sum(q[3] for q in r) == len(ix)
    m = pd.concat([q[0] for q in r]).groupby(["type", "modality"]).sum().reset_index()
    m["type"] = cat("lineage")[m["type"].values]
    m["modality"] = cat("modality")[m.modality.values]
    write(m, "qc_all.tsv")
    den = sum(q[2] for q in r)
    num = sum(q[1] for q in r)
    for y, n in [
        (den, "coverage"),
        (np.divide(num, den, where=den > 0, out=np.full_like(num, np.nan)), "score"),
    ]:
        z = pd.DataFrame(y, index=cat("cluster"), columns=fam.family)
        z = z.loc[key.cluster]
        z.to_csv("cluster_" + n + ".tsv", sep="\t", float_format="%.8g")
