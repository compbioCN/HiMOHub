from common import *
import csv, sys, multiprocessing as mp
from collections import defaultdict
from scipy.sparse import csr_matrix
from threadpoolctl import threadpool_limits

threadpool_limits(1)
R = defaultdict(list)
with open(HERE / "dorothea_hs.tsv") as f:
    for d in csv.DictReader(f, delimiter="\t"):
        if d["confidence"] in ("A", "B"):
            R[d["tf"]].append((d["target"], int(d["mor"]), d["confidence"]))
assert len(R) == 118 and sum(map(len, R.values())) == 6408


def build(i):
    out = target(i)
    p, meta = project(i)
    if (out / "tf.json").is_file() and "--resume" in sys.argv:
        return
    N = meta["n"]
    with np.load(p / "genes.npz") as h:
        eligible = (
            (h["measured"] == N) & (h["detect"] >= max(3, N * 0.0005)) & (h["variance"] > 1e-8)
        )
        idx = np.flatnonzero(eligible)
        var = h["variance"][idx]
        overall = h["sum"][idx]
    z = {g: j for j, g in enumerate(genes[idx])}
    W = []
    ids = []
    tfs = []
    reg = []
    for tf, lst in sorted(R.items()):
        use = [(g, d, c) for g, d, c in lst if g in z and g != tf]
        if len(use) < max(5, len(lst) * 0.5):
            continue
        ids.extend((len(tfs), z[g]) for g, d, c in use)
        W.extend(d for g, d, c in use)
        tfs.append(tf)
        reg.append(
            {
                "tf": tf,
                "targets": len(use),
                "total": len(lst),
                "genes": " ".join(("+" if d > 0 else "-") + g for g, d, c in use),
                "tier": "".join(sorted(set(c for g, d, c in use))),
            }
        )
    groups = ["lineage", "subtype", "local"]
    ng = {}
    data = {}
    if len(tfs):
        mtx = csr_matrix((np.asarray(W, "d"), tuple(np.asarray(ids).T)), shape=(len(tfs), len(z)))
        norms = np.sqrt(
            np.asarray(mtx.multiply(mtx).sum(1) - np.square(np.asarray(mtx.sum(1))) / len(z))
        )
    else:
        mtx = None
    for k in groups:
        names = meta["fields"][k]
        counts = np.array([v["n"] for v in names])
        ii = np.flatnonzero((counts >= 10) & (N - counts >= 10))
        assert counts.sum() == N
        if mtx is not None and len(ii):
            with np.load(p / (k + "_agg.npz")) as h:
                s = h["s"][idx, :][:, ii].astype("d")
                assert np.all(h["n"][idx, :] == counts)
            # Signed regulon fit to regularized standardized group-to-complement differences.
            d = (s / counts[ii] - (overall[:, None] - s) / (N - counts[ii])) / np.sqrt(
                var[:, None] + 0.02
            )
            d -= d.mean(0)
            den = np.linalg.norm(d, axis=0)
            corr = np.clip((mtx @ d) / norms / np.maximum(den[None, :], 1e-15), -0.999999, 0.999999)
            t = corr * np.sqrt((len(z) - 2) / (1 - corr**2))
            t[:, den < 1e-10] = np.nan
            assert t.shape == (len(tfs), len(ii))
        else:
            t = np.empty((0, len(ii)), dtype="f")
        data[k] = t.astype("f")
        ng[k] = [
            dict(
                label=(
                    subtitles[i]["subtypes"][j]["label"] if k == "subtype" else names[j]["label"]
                ),
                n=int(counts[j]),
            )
            for j in ii
        ]
    with open(out / "tf.tmp", "wb") as f:
        np.savez_compressed(f, **data)
    os.replace(out / "tf.tmp", out / "tf.npz")
    nrows = {k: int(np.isfinite(v).sum()) for k, v in data.items()}
    total = sum(nrows.values())
    info = dict(
        id=i,
        available=total > 0,
        groups=[k for k in groups if nrows[k]],
        factors=tfs,
        rows=total,
        counts=nrows,
        background=len(idx),
        profiles=N,
        labels=ng,
        network=reg,
    )
    if not total:
        info["reason"] = (
            "No group with at least 10 profiles on each side."
            if len(tfs)
            else "Insufficient expressed regulon targets."
        )
    dump(info, out / "tf.json")
    return i, len(tfs), total


if __name__ == "__main__":
    with mp.Pool(3) as pool:
        for result in pool.imap_unordered(build, [83] + [i for i in range(260) if i != 83]):
            print(result, flush=True)
