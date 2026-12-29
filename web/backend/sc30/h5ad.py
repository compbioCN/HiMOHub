"""Interoperable project H5AD, using the exact named reference atlas cells in study-local order."""

from build import H, W, base, ptrs, ptr, units, cover, studies, genes
import anndata as ad, h5py, numpy as np, pandas as pd, ctypes as ct
import os, json, csv, math, time, shutil, sys, traceback, fcntl
from multiprocessing import get_context
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

O = W / "h5ad"
O.mkdir(exist_ok=True)
pack = ct.CDLL(str(W / "pack.so"))
pack.encode.restype = ct.c_size_t
CHUNK = 262144
labels = json.loads((H / "subtype_index.json").read_text())["projects"]


def encode(view):
    n = view.size
    buf = np.empty(n * 5, "u1")
    length = pack.encode(ptr(buf), ptr(view), n, buf.size)
    assert length > 0
    return memoryview(buf)[:length]


def make(i):
    start = time.time()
    fn = O / f"{i}.h5ad"
    tmp = O / f"{i}.tmp"
    if fn.is_file():
        return (i, "existing", fn.stat().st_size)
    if shutil.disk_usage(O).free < 1_500_000_000_000:
        raise OSError("H5AD export paused due to reserve")
    m, arrays, meta, obs, det = base(i)
    n = m["profiles"]
    folder = H / "data" / str(i)
    data = json.loads((folder / "info.json").read_text())
    fields = data["fields"]
    fields["subtype"] = labels[i]["subtypes"]
    keys = [
        "lineage",
        "subtype",
        "local",
        "modality",
        "tissue",
        "disease",
        "arm",
        "treatment",
        "inflammation",
    ]
    idx = pd.Index([f"HIM{i:03d}-C{v + 1:07d}" for v in range(n)], dtype="object")
    frame = pd.DataFrame(index=idx)
    with np.load(folder / "layout.npz") as z:
        for name in keys:
            lab = [v["label"] for v in fields[name]]
            vec = z[name]
            if len(lab) == len(set(lab)):
                frame[name] = pd.Categorical.from_codes(vec, lab)
            else:
                frame[name] = pd.Categorical(np.asarray(lab, dtype=object)[vec])
        xy = np.column_stack([z["x"], z["y"]])
    code = [f"U{k + 1:04d}" for k in range(len(units[i]))]
    lengths = np.array([b - a for k, a, b, o in units[i]], "i4")
    offsets = np.array([o for k, a, b, o in units[i]], "i4")
    frame["unit"] = pd.Categorical.from_codes(np.repeat(np.arange(len(code)), lengths), code)
    landmarks = np.zeros(n, dtype=bool)
    landmarks[np.load(folder / "anchors.npy")] = True
    frame["umap_landmark"] = landmarks
    assert int(landmarks.sum()) == m["landmarks"]
    g = np.flatnonzero(obs > 0).astype("i4")
    k = g.size
    var = pd.DataFrame(index=pd.Index([genes[j] for j in g], dtype="object"))
    var["n_measured"] = obs[g]
    var["n_positive"] = det[g]
    measured = cover[np.array([k for k, *_ in units[i]], "i4")][:, g].T
    assert np.array_equal(measured.astype("i8") @ lengths, obs[g])
    # Each column j of varm['measured_by_unit'] corresponds to uns['unit_names'][j].
    a = ad.AnnData(
        X=None,
        obs=frame,
        var=var,
        obsm={"X_umap": xy},
        uns=dict(
            project=m["project"],
            study_id=i,
            unit_names=np.asarray(code, dtype="object"),
            scale="log1p normalized expression per 10000",
            missing="Use obs.unit and uns.unit_names to mask unmeasured entries with varm.measured_by_unit.",
            population="reference atlas named cells and nuclei",
            umap_method=data["method"],
        ),
        varm={"measured_by_unit": measured},
    )
    a.write_h5ad(tmp, compression="gzip", compression_opts=1)
    del a, frame
    counts = np.concatenate(([0], np.cumsum(det[g], dtype="i8")))
    nnz = int(counts[-1])
    assert nnz == m["nonzero_values"]
    # Populate sparse slots in gene slabs to limit memory in million-cell studies.
    with h5py.File(tmp, "a") as h, ThreadPoolExecutor(3 if nnz >= 850_000_000 else 1) as tp:
        if "X" in h:
            del h["X"]
        xx = h.create_group("X")
        xx.attrs["encoding-type"] = "csc_matrix"
        xx.attrs["encoding-version"] = "0.1.0"
        xx.attrs["shape"] = np.array([n, k], dtype="i8")
        xx.create_dataset("indptr", data=counts)
        size = min(CHUNK, nnz)
        dsets = [
            xx.create_dataset(
                key,
                shape=(nnz,),
                dtype=typ,
                chunks=(size,),
                compression="gzip",
                compression_opts=1,
                shuffle=True,
            )
            for key, typ in [("indices", "i4"), ("data", "f4")]
        ]
        prev = 0
        a = 0
        buffers = [np.empty(32_000_000 + size + int(n), typ) for typ in ("i4", "f4")]
        samples = {}
        while a < k:
            b = min(
                k,
                max(a + 1, int(np.searchsorted(counts, counts[a] + 32_000_000, side="right") - 1)),
            )
            carry = int(counts[a]) - prev
            length = int(counts[b]) - prev
            assert carry < size and length <= len(buffers[0])
            pack.collect(
                a,
                b,
                ptr(g),
                len(units[i]),
                *[ptrs(arr) for arr in arrays],
                ptr(offsets),
                ptr(counts),
                *[ptr(buf[carry:]) for buf in buffers],
            )
            for j in (a, (a + b) // 2, b - 1):
                off = int(counts[j]) - prev
                end = int(counts[j + 1]) - prev
                if end > off:
                    sel = [off, (off + end) // 2, end - 1]
                    samples[j] = (buffers[0][sel].copy(), buffers[1][sel].copy())
            step = length // size * size
            for ds, buf in zip(dsets, buffers):
                for offset, compressed in enumerate(
                    tp.map(encode, [buf[l : l + size] for l in range(0, step, size)])
                ):
                    ds.id.write_direct_chunk((prev + size * offset,), compressed)
                if b == k and step < length:
                    ds[prev + step :] = buf[step:length]
                if b < k:
                    buf[: length - step] = buf[step:length]
            prev += step
            a = b
    with h5py.File(tmp) as h:
        assert int(h["X/indptr"][-1]) == nnz
        for j, (ix, val) in samples.items():
            sl = slice(int(counts[j]), int(counts[j + 1]))
            sel = [0, (sl.stop - sl.start) // 2, -1]
            assert np.array_equal(ix, h["X/indices"][sl][sel])
            assert np.array_equal(val, h["X/data"][sl][sel])
            # Also verify against the unmodified source unit arrays.
            for idx0, value in zip(ix, val):
                u = np.searchsorted(offsets, idx0, side="right") - 1
                srcptr = arrays[0][u]
                lo = srcptr[g[j]]
                hi = srcptr[g[j] + 1]
                rr = arrays[1][u][lo:hi]
                q = np.searchsorted(rr, idx0 - offsets[u])
                assert rr[q] + offsets[u] == idx0 and arrays[2][u][lo + q] == value
    test = ad.read_h5ad(tmp, backed="r")
    assert test.shape == (n, k) and test.X.format == "csc"
    assert np.array_equal(test.obsm["X_umap"], xy) and np.array_equal(
        test.varm["measured_by_unit"], measured
    )
    assert test.obs_names[0] == f"HIM{i:03d}-C0000001"
    for j in list(samples)[:4]:
        assert test.X[:, j].nnz == det[g[j]]
    test.file.close()
    tmp.replace(fn)
    return (i, round(time.time() - start, 2), fn.stat().st_size)


def worker(i):
    try:
        return make(i)
    except Exception:
        traceback.print_exc()
        return (i, "failed", 0)


if __name__ == "__main__":
    os.umask(0o077)
    fd = open(W / "h5ad.lock", "a")
    fcntl.flock(fd, fcntl.LOCK_EX | fcntl.LOCK_NB)
    if sys.argv[1] != "build":
        print(make(int(sys.argv[1])))
        sys.exit()
    agenda = sorted(
        list(csv.DictReader((W / "input_coverage.tsv").open(), delimiter="\t")),
        key=lambda q: -int(q["nonzero_values"]),
    )
    top = [0, 81, 102, 24]
    ids = top + [int(x["id"]) for x in agenda if int(x["id"]) not in top]
    with get_context("fork").Pool(int(sys.argv[2]), maxtasksperchild=8) as pool:
        for count, result in enumerate(pool.imap_unordered(worker, ids), 1):
            print(count, *result, time.asctime(), flush=True)
    assert len(list(O.glob("*.h5ad"))) == 260
