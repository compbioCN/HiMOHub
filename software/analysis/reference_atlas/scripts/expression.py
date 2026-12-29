from records import *
import h5py

dest = Path("release")
xd = dest / "expression"
xd.mkdir(parents=True, exist_ok=True)


def ranges(Q):
    # keep release ordering stable when adding a new source branch
    runs = []
    for extra in [False, True]:
        chunk = []
        n = 0
        for c in Q:
            if (c["source"] == "technical_extra") != extra:
                continue
            if n >= 145000 or len(chunk) >= 30:
                runs.append(chunk)
                chunk = []
                n = 0
            chunk.append(c)
            n += int(c["final"])
        if chunk:
            runs.append(chunk)
    return runs


def block(pair):
    i, q = pair
    path = xd / (str(i).zfill(4) + ".h5")
    temp = path.with_suffix(".part")
    us = "|".join(c["unit"] for c in q)
    if path.exists():
        with h5py.File(path) as f:
            assert us == f.attrs["units"]
        return
    with h5py.File(temp, "w", libver="latest") as f:
        f.attrs["units"] = us
        ptr = [0]
        tr = []
        data = f.create_dataset(
            "data",
            (0,),
            maxshape=(None,),
            dtype="f4",
            chunks=(131072,),
            compression="lzf",
            shuffle=True,
        )
        idx = f.create_dataset(
            "indices",
            (0,),
            maxshape=(None,),
            dtype="i4",
            chunks=(131072,),
            compression="lzf",
            shuffle=True,
        )
        end = 0
        for c in q:
            d = Path(c["path"])
            u = c["unit"]
            r = cache(u)
            keep = np.load(r / "final.npy")
            cols = np.load(r / "genes.npy")
            assert len(keep) == int(c["final"])
            X = loadx(d)
            tr.append((u, len(keep), end))
            for a in range(0, len(keep), 25000):
                y = limit(norm(X[keep[a : a + 25000]], int(c["scale"])), cols, len(sid))
                y.sum_duplicates()
                assert np.all(np.isfinite(y.data)) and np.min(y.data) >= 0
                nex = end + y.nnz
                data.resize((nex,))
                idx.resize((nex,))
                data[end:nex] = y.data
                idx[end:nex] = y.indices
                ptr.extend(end + y.indptr[1:].astype("i8"))
                end = nex
            del X
        f.create_dataset("indptr", data=np.array(ptr, dtype="i8"))
        f.attrs["n"] = len(ptr) - 1
        f.attrs["nnz"] = end
        f.attrs["unit_ranges"] = json.dumps(tr)
    temp.rename(path)
    return i


if __name__ == "__main__":
    batches = ranges(catalog())
    print(len(batches), time.ctime())
    with mp.get_context("fork").Pool(32) as t:
        for i, x in enumerate(t.imap_unordered(block, enumerate(batches))):
            if i % 10 == 0:
                print(i, x, time.ctime())
