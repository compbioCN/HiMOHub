"""Competitive co-expression tests per pair. Stratify self and between-group edges."""

from compile30 import *

pair = ct.CDLL(str(H / "pairs30.so")).cci
pair.argtypes = [ct.c_int] * 2 + [ct.c_void_p] * 10
pair.restype = ct.c_int
lr = json.loads((D / "pairs.json").read_text())
sub = [[gi[g.upper()] for g in x.split("_")] for a in lr for x in a]
idx = np.array([y for x in sub for y in x])
offsets = np.cumsum([0] + [len(x) for x in sub[:-1]])


def one(i):
    o = D / str(i)
    meta = json.loads((o / "info.json").read_text())
    tot = 0
    sig = 0
    for level in kinds:
        base = o / level
        counts = np.asarray(meta["levels"][level]["n"])
        with np.load(base / "cci.npz") as z:
            keep = z["kept"]
            L = z["L"]
            R = z["R"]
            ct0 = z["count"]
            tested = z["tested"]
        with np.load(S / "data" / str(i) / (level + "_agg.npz")) as z:
            cnt = z["n"][idx][:, keep]
        assert len(idx) == len(cnt)
        cov = np.minimum.reduceat((cnt >= 0.8 * counts[keep]) & (cnt >= 5), offsets, axis=0).astype(
            "u1"
        )
        mL, mR = cov[::2], cov[1::2]
        assert np.array_equal(mL.astype("f").T @ mR.astype("f"), tested)
        assert not np.any((L > 0) & ~mL.astype(bool)) and not np.any((R > 0) & ~mR.astype(bool))
        ptr = np.cumsum(np.r_[0, ct0.ravel()], dtype="i8")
        n = int(ptr[-1])
        ix = np.zeros(n, "i4")
        bg = ix.copy()
        p = np.zeros(n, "f")
        q = p.copy()
        arr = [np.ascontiguousarray(a) for a in (L, R, mL, mR, ptr, tested, ix, bg, p, q)]
        assert pair(len(lr), len(keep), *(a.ctypes.data for a in arr)) == 0
        assert np.all((p > 0) & (p <= q) & (q <= 1)) and np.all(bg >= 1)
        tot += n
        sig += int((q < 0.05).sum())
        rank = np.empty(n, dtype=[("index", "u2"), ("bg", "i4"), ("p", "f"), ("q", "f")])
        rank["index"] = ix
        rank["bg"] = bg
        rank["p"] = p
        rank["q"] = q
        with (base / "pairs.tmp").open("wb") as f:
            np.save(f, rank)
        os.replace(base / "pairs.tmp", base / "pairs.npy")
        np.savez_compressed(base / "tested.npz", L=mL, R=mR)
    return i, tot, sig


if __name__ == "__main__":
    os.umask(0o077)
    with get_context("fork").Pool(6) as pool:
        for result in pool.imap_unordered(one, range(260)):
            print(*result, flush=True)
