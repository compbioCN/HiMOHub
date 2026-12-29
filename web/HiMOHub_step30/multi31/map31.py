from base31 import *
from perstudy import service as b
import ctypes, zlib

lib = ctypes.CDLL(str(P / "map.so"))
ptr = lambda a: ctypes.c_void_p(a.ctypes.data)
DEST = P / "maps"
DEST.mkdir(exist_ok=True)


def study(i):
    d = DEST / str(i)
    d.mkdir(exist_ok=True)
    if (d / "meta.json").exists():
        return
    l = np.load(b.path(i) / "layout.npz")
    x, y = l["x"].astype("d"), l["y"].astype("d")
    assert np.isfinite(x + y).all()
    r = 160
    w = max(np.ptp(x), np.ptp(y)) * 0.5
    bin = np.floor((x - x.min() + (2 * w - np.ptp(x)) / 2) * (r - 1) / (2 * w)).astype(
        "i"
    ) + r * np.floor((y.max() - y + (2 * w - np.ptp(y)) / 2) * (r - 1) / (2 * w)).astype("i")
    assert bin.max() < r * r and bin.min() >= 0
    used, codes = np.unique(bin, return_inverse=True)
    codes = codes.astype("i")
    mats = []
    cover = []
    nb = []
    for u, off, n in b._UNITS[i]:
        ix = codes[off : off + n]
        nb.append(np.bincount(ix, minlength=len(used)))
        cover.append(b._COVER[u])
        mats.append(
            [ix]
            + [
                np.load(b.path(i) / str(u) / (t + ".npy"), mmap_mode="r")
                for t in ["ptr", "row", "value"]
            ]
        )
    live = np.any(cover, axis=0)
    np.savez_compressed(d / "bins.npz", used=used, count=nb, mask=cover)
    assert sum(map(sum, nb)) == len(x)
    offsets = [0]
    det = 0
    sent = []
    with (d / "values.z").open("wb") as f:
        for j in range(0, len(live), 256):
            n = min(len(live) - j, 256)
            out = np.zeros((n, len(used)), dtype="f")
            hits = np.zeros_like(out, dtype="i")
            for unit in mats:
                lib.add_map(n, j, len(used), *(ptr(a) for a in unit), ptr(out), ptr(hits))
            det += int(hits.sum(dtype="int64"))
            for k in range(n):
                if live[k + j]:
                    if len(sent) < 2 and hits[k].sum() > 0:
                        sent.append(k + j)
                    f.write(zlib.compress(out[k].tobytes() + hits[k].tobytes(), 1))
                offsets.append(f.tell())
    np.save(d / "offset.npy", np.array(offsets, "i8"))
    assert det == int(audit[i]["nonzero_values"])
    mark = {}
    for level in ["lineage", "local", "subtype"]:
        tags = b.info(i)["fields"][level]
        v = np.load(W / "sc30/stats" / f"{i}_{level}.npy", mmap_mode="r")
        a = []
        with np.load(b.path(i) / (level + "_agg.npz")) as f:
            s = f["s"]
            n = f["n"]
            p = f["p"]
        for j, t in enumerate(tags):
            z, fc, pv, qv = v[j]
            ok = (z > 0) & (qv > 1.30103) & (p[:, j] >= 0.1 * n[:, j])
            jj = np.flatnonzero(ok)
            jj = jj[np.argsort(-z[jj], kind="stable")[:6]]
            a.append(
                [
                    dict(
                        gene=b._GENES[h],
                        z=float(z[h]),
                        logq=float(qv[h]),
                        mean=float(s[h, j] / n[h, j]),
                        pct=float(100.0 * int(p[h, j]) / n[h, j]),
                    )
                    for h in jj
                ]
            )
        mark[level] = a
    (d / "leaders.json").write_text(json.dumps(mark, allow_nan=False))
    with (d / "values.z").open("rb") as f:
        for j in sent:
            f.seek(offsets[j])
            v = np.frombuffer(zlib.decompress(f.read(offsets[j + 1] - offsets[j])), "f", len(used))
            t = b.values(i, [j]).ravel()
            assert np.allclose(v, np.bincount(codes, weights=np.nan_to_num(t)), rtol=0.0001)
    result = dict(
        id=i,
        project=audit[i]["project"],
        profiles=len(x),
        genes=int(live.sum()),
        side=r,
        bins=len(used),
        nonzero=det,
        bytes=offsets[-1],
        tested=len(sent),
    )
    (d / "meta.json").write_text(json.dumps(result))
    print("OK", i, result["genes"], offsets[-1], flush=True)


audit = list(csv.DictReader((W / "sc30/coverage.tsv").open(), delimiter="\t"))
if __name__ == "__main__":
    with get_context("fork").Pool(18) as p:
        p.map(
            study,
            [137]
            + sorted([i for i in range(260) if i != 137], key=lambda i: -int(audit[i]["profiles"])),
            chunksize=1,
        )
