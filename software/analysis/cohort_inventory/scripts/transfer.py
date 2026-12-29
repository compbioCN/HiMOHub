"""Project eligible library-only cells to the frozen 16 lineage-specific state spaces."""

from states import *

fdir = Path("classify")
codes = ["Unassigned"] + np.load(fdir / "model.npz")["labels"].tolist()
models = {}


def calibration():
    out = []
    for (l,), r in group(read("states/coordinates.tsv.gz"), "lineage").items():
        model = np.load("states/" + l + ".npz")
        cent = model["centroids"]
        xx = np.array([[x["p" + str(i)] for i in range(20)] for x in r], float)
        dist = cdist(xx, cent)
        pred = dist.argmin(1)
        vals = np.sort(dist, axis=1)
        assert (pred + 1 == np.array([int(a["state"].split(".")[1]) for a in r])).mean() > 0.999
        mx = []
        mn = []
        for i in range(len(cent)):
            v = vals[pred == i]
            a = np.quantile(v[:, 0], 0.95)
            b = np.quantile(v[:, 1] - v[:, 0], 0.10)
            out.append(
                dict(
                    state=l + "." + str(i + 1),
                    lineage=l,
                    n_fit=len(v),
                    distance_max=a,
                    margin_min=b,
                )
            )
            mx.append(a)
            mn.append(b)
        models[l] = (
            cent,
            model["chosen"],
            model["scale"],
            model["basis"],
            np.array(mx),
            np.array(mn),
        )
    save(fdir / "thresholds.tsv", out)


src = Path("expanded_cells")


def job(r):
    f = r["file_id"]
    path = src / r["path"]
    q = np.load(fdir / f[:2] / (f + ".npz"))["code"]
    out = []
    target = fdir / "states" / f[:2]
    target.mkdir(exist_ok=True, parents=True)
    x = sp.load_npz(path).tocsr()
    d = np.load(path)
    assert len(q) == x.shape[0]
    m = np.column_stack([d["total_umi"], d["features"], d["mt_umi"]]).astype("f")
    m = np.column_stack([m[:, 0], m[:, 0], m])
    mask = d["mapped"].astype(bool)
    ans = np.zeros(len(q), "u1")
    for h, n in enumerate(np.bincount(q)):
        if n == 0:
            continue
        l = codes[h]
        s = np.flatnonzero(q == h)
        if l in models and n >= 100:
            C, sel, scale, basis, mx, mn = models[l]
            observed = mask[sel]
            if observed.mean() >= 0.95:
                mat = x[s][:, sel]
                W = technical(m[s])
                coef = np.zeros((4, len(sel)))
                V = np.linalg.pinv(W)
                for i in range(0, n, 16000):
                    sl = slice(i, i + 16000)
                    coef += V[:, sl] @ normcell(mat[sl].toarray(), m[s[sl], 2])
                for i in range(0, n, 16000):
                    sl = slice(i, i + 16000)
                    U = normcell(mat[sl].toarray(), m[s[sl], 2]) - W[sl] @ coef
                    Y = proj(np.clip(U / scale, -5, 5), basis)
                    dist = cdist(Y, C)
                    pred = dist.argmin(1)
                    D = np.sort(dist, axis=1)
                    eligible = (D[:, 0] <= mx[pred]) & (D[:, 1] - D[:, 0] >= mn[pred])
                    ans[s[sl]] = np.where(eligible, pred + 1, 0)
        for k, count in enumerate(np.bincount(ans[s])):
            if count:
                out.append(
                    dict(
                        file_id=f,
                        project=r["project"],
                        level=r["level"],
                        lineage=l,
                        state=l + "." + str(k) if k else "Unassigned",
                        cells=count,
                        n_lineage=n,
                        fraction=count / n,
                    )
                )
    np.savez_compressed(target / (f + ".npz"), state_id=ans)
    return out


if __name__ == "__main__":
    calibration()
    with ProcessPoolExecutor(7) as pool:
        res = list(pool.map(job, read("expanded_cells/index.tsv"), chunksize=3))
    a = list(itertools.chain.from_iterable(res))
    save("classify/projection.tsv.gz", a)
    print(len(res), sum(int(r["cells"]) for r in a if r["state"] != "Unassigned"))
