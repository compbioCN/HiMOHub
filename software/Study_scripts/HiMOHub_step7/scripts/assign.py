from states import *
from scipy.stats import norm


def ref():
    base = []
    rng = np.random.default_rng(33)
    for f in sorted(cache.glob("*.sub.npz")):
        l, j = f.name.split(".")[:2]
        if l in mix:
            continue
        x, m, use, ix = unpack(f)
        ii = np.flatnonzero(use)
        if len(ii) < 60:
            continue
        ii = rng.choice(ii, min(450, len(ii)), replace=False)
        base.append((l, origin(j), x[ii], m[ii, 2]))
    labels = sorted(set(r[0] for r in base))
    mat = sp.vstack([r[2] for r in base], format="csr")
    v = normalize(mat, np.concatenate([r[3] for r in base]))
    y = np.concatenate([np.repeat(labels.index(r[0]), r[2].shape[0]) for r in base])
    b = np.concatenate([np.repeat(r[1], r[2].shape[0]) for r in base])

    def stats(ix):
        means = np.zeros((len(labels), len(panel)), dtype="f")
        for i in range(len(labels)):
            a = ix & (y == i)
            if sum(a) > 0:
                means[i] = np.asarray(v[a].mean(0)).ravel()
        med = means[means.sum(1) > 0].mean(0)
        proto = np.maximum(0, (means - med) / (med + 0.025) ** 0.5)
        for row in proto:
            row[row < np.sort(row)[-40]] = 0
        return proto

    S = np.zeros(len(y))
    pred = np.zeros(len(y), int)
    margin = S.copy()
    for src in sorted(set(b)):
        keep = b != src
        pr = stats(keep)
        pred[~keep], S[~keep], margin[~keep] = vote(v[~keep], pr)
    out = []
    th = []
    for i, l in enumerate(labels):
        use = pred == i
        n = sum(y == i)
        nc = len(set(b[y == i]))
        cuts = []
        for c in np.arange(0, 0.4, 0.01):
            z = use & (S >= 0.15) & (margin >= c)
            nhit = np.sum(z & (y == i))
            precision = nhit / max(1, z.sum())
            if z.sum() >= 100 and nc >= 2 and precision >= 0.85 and len(set(b[z & (y == i)])) >= 2:
                cuts.append((c, z))
                break
        cut, sel = cuts[0] if cuts else (2.0, use & False)
        th.append(cut)
        out.append(
            dict(
                code=i + 1,
                lineage=l,
                reference_blocks=nc,
                reference_cells=n,
                predicted=use.sum(),
                raw_precision=sum(use & (y == i)) / max(1, sum(use)),
                min_margin=cut,
                enabled=int(bool(cuts)),
                kept=sum(sel),
                precision=sum(sel & (y == i)) / max(1, sum(sel)),
                recall=sum(sel & (y == i)) / n,
            )
        )
    save("classify/calibration.tsv", out)
    np.savez(
        "classify/model.npz",
        profiles=stats(np.ones(len(y), bool)),
        limits=np.array(th),
        labels=np.array(labels),
    )


def normalize(x, n):
    x = x.astype("f")
    x.data = np.log1p(x.data * np.repeat(1e4 / n.astype("f"), np.diff(x.indptr)))
    return x


def vote(x, proto):
    a = proto / np.maximum(1.0e-7, np.linalg.norm(proto, axis=1)[:, None])
    z = x @ a.T
    z /= np.maximum(1e-7, np.sqrt(np.asarray(x.multiply(x).sum(1))))
    pred = z.argmax(1)
    top = np.partition(z, -2, axis=1)[:, -2:]
    return pred, top[:, 1], top[:, 1] - top[:, 0]


src = Path("expanded_cells")
dest = Path("classify")


def apply_shard(r):
    file = src / r["path"]
    m = np.load("classify/model.npz")
    proto = m["profiles"]
    x = sp.load_npz(file).tocsr()
    meta = np.load(file)
    ok = meta["mapped"].astype(bool)
    n = meta["total_umi"]
    pr = proto * ok[None, :]
    cells = normalize(x, n)
    pid, s, delta = vote(cells, pr)
    coverage = pr.sum(1) / np.maximum(1e-8, proto.sum(1))
    label = np.where(
        (s >= 0.15) & (delta >= m["limits"][pid]) & (coverage[pid] >= 0.8), pid + 1, 0
    ).astype("u1")
    fname = r["file_id"]
    out = dest / fname[:2]
    out.mkdir(exist_ok=True)
    np.savez_compressed(
        out / (fname + ".npz"), code=label, margin=delta.astype("f2"), cosine=s.astype("f2")
    )
    L = ["Unassigned"] + m["labels"].tolist()
    return [
        dict(
            file_id=fname,
            project=r["project"],
            level=r["level"],
            lineage=L[i],
            cells=int(z),
            fraction=z / len(label),
        )
        for i, z in enumerate(np.bincount(label))
        if z
    ]


if __name__ == "__main__":
    assert panel == [x["gene"] for x in read("expanded_cells/panel.tsv")]
    ref()
    with ProcessPoolExecutor(6) as pool:
        res = list(pool.map(apply_shard, read("expanded_cells/index.tsv"), chunksize=4))
    save("classify/labels.tsv", sum(res, []))
    print(len(res), sum(z["cells"] for a in res for z in a if z["lineage"] != "Unassigned"))
