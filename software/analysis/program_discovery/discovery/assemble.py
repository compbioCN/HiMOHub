"""Freeze reference atlas named rows, reconstruct sparse count strata with exact feature maps."""

from pathlib import Path
import os, sys, json, hashlib, struct, zipfile, time
import pandas as pd, numpy as np, h5py
import scipy.sparse as sp
from multiprocessing import get_context

sparse = sp
d = Path(__file__).resolve().parent
src = d.parents[1] / "reference_atlas"
rel = src / "release"
dest = d / "pseudobulk"
frozen = d / "population"
for folder in [dest, frozen]:
    folder.mkdir(exist_ok=True)


def read(p):
    return pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False)


fields = "unit block project modality donor reference_class diagnosis_code disease tissue site treatment inflammation source_context lineage cluster scale".split()


def freeze():
    sys.path.insert(0, str(rel))
    from figure_selection import figure_mask

    ix = np.load(rel / "analysis_rows.npy")
    assert np.array_equal(np.flatnonzero(figure_mask()), ix) and len(ix) == 23031807
    names = {}
    with h5py.File(rel / "HiMOHub.h5ad") as f:
        o = f["obs"]
        assert list(f["var"][f["var"].attrs["_index"]].asstr()[:]) == list(
            read(src / "core/genes.tsv").gene
        )
        for k in fields + ["confidence", "subtype", "label"]:
            names[k] = o[k + "/categories"].asstr()[:].tolist()
            c = o[k + "/codes"][:][ix]
            if c.min() < 0:
                c = c.astype("int32")
                c[c < 0] = len(names[k])
                names[k].append("")
            np.save(frozen / k, c)
        for k in [
            "total",
            "ng",
            "mt",
            "source_index",
            "neighbour_vote",
            "subcluster_vote",
            "row",
            "source_label_used",
        ]:
            np.save(frozen / k, o[k][:][ix])
        for k in ["X_umap", "X_umap_within"]:
            np.save(frozen / k, f["obsm/" + k][:][ix])
    np.save(frozen / "archive_row", ix)
    (frozen / "categories.json").write_text(json.dumps(names, indent=1))
    (frozen / "checksums.tsv").write_text(
        "file\tsha256\n"
        + "".join(
            f"{p.name}\t{hashlib.sha256(p.read_bytes()).hexdigest()}\n"
            for p in sorted(frozen.glob("*.npy"))
        )
    )
    print("filtered and checked", len(ix), flush=True)


def arr(k):
    return np.load(frozen / (k + ".npy"), mmap_mode="r")


def read_csr(path):
    """Memory-map uncompressed CSR members to avoid expanding all source shards."""
    with zipfile.ZipFile(path) as archive, open(path, "rb") as f:
        if any(m.compress_type != zipfile.ZIP_STORED for m in archive.infolist()):
            return sparse.load_npz(path).tocsr()

        def array(name):
            m = archive.getinfo(name + ".npy")
            f.seek(m.header_offset + 26)
            name_size, extra_size = struct.unpack("<HH", f.read(4))
            f.seek(name_size + extra_size, 1)
            version = np.lib.format.read_magic(f)
            assert version == (1, 0)
            shape, order, dtype = np.lib.format.read_array_header_1_0(f)
            assert not dtype.hasobject and not order
            return np.memmap(path, dtype, mode="r", shape=shape, offset=f.tell())

        assert array("format").item() == b"csr"
        return sparse.csr_matrix(
            (array("data"), array("indices"), array("indptr")),
            shape=tuple(array("shape")),
            copy=False,
        )


def chunk(u):
    s, t = ix.searchsorted([u.start, u.stop])
    n = t - s
    if n == 0:
        return (u.unit, 0, 0, 0, 0)
    g = dest / (u.unit + ".npz")
    h = dest / (u.unit + ".tsv")
    if g.exists() and h.exists():
        x = read(h)
        return (u.unit, n, len(x), x.total.astype(float).sum(), x.mapped.astype(float).sum())
    sel = slice(s, t)
    j = code["source_index"][sel]
    assert np.unique(j).size == n
    x = pd.DataFrame({k: code[k][sel] for k in fields})
    gr = x.groupby(fields, sort=False, dropna=False)
    i = gr.ngroup().to_numpy()
    total = code["total"][sel].astype("float64")
    tab = x.loc[~x.duplicated()].reset_index(drop=True)
    for k in fields:
        tab[k] = vocab[k][tab[k].values]
    assert (tab.unit == u.unit).all()
    tab["n"] = np.bincount(i)
    tab["total"] = np.bincount(i, weights=total)
    for k in ["ng", "mt", "neighbour_vote"]:
        val = code[k][sel]
        ok = np.isfinite(val) & (val >= 0)
        tab[k + "_n"] = np.bincount(i[ok], minlength=len(tab))
        tab[k + "_sum"] = np.bincount(i[ok], weights=val[ok], minlength=len(tab))
    mapping = np.load(src / "core/units" / u.unit / "genes.npy")
    pos = np.where(mapping >= 0)[0]
    assert np.array_equal(np.unique(mapping[pos]), measured[u.Index].indices)
    mat = read_csr(src / u.matrix)
    assert mat.shape[1] == len(mapping) and j.min() >= 0 and j.max() < mat.shape[0]
    counts = u.scale == "counts"
    op = sp.csr_matrix((np.ones(len(j), dtype="float64"), (i, j)), shape=(len(tab), mat.shape[0]))
    Y = op @ mat
    if counts:
        assert np.all(Y.data >= 0) and (Y.data == np.rint(Y.data)).all(), u.unit
        assert np.allclose(Y.sum(1).A1, tab.total, rtol=1e-6, atol=0.5), (
            u.unit,
            np.max(np.abs(Y.sum(1).A1 - tab.total)),
        )
    matrix = sp.csr_matrix(
        (np.ones(len(pos)), (pos, mapping[pos])), shape=(len(mapping), measured.shape[1])
    )
    Z = Y @ matrix
    if counts:
        assert Z.max() < 2**31
        Z = Z.astype(np.int32)
    else:
        Z = Z.astype(np.float32)
    Z.sort_indices()
    tab["mapped"] = Z.sum(1).A1
    sp.save_npz(g, Z, compressed=False)
    tab["unit_row"] = range(len(tab))
    tab["measurement_id"] = u.Index
    tab.to_csv(h, sep="\t", index=False)
    return u.unit, n, len(tab), tab.total.sum(), tab.mapped.sum()


if __name__ == "__main__":
    if not (frozen / "checksums.tsv").exists():
        freeze()
    vocab = {
        k: np.array(v) for k, v in json.loads((frozen / "categories.json").read_text()).items()
    }
    code = {k: arr(k) for k in fields + ["source_index", "total", "mt", "ng", "neighbour_vote"]}
    ix = arr("archive_row")
    measured = sp.load_npz(rel / "measured_genes.npz").tocsr().astype(bool)
    measured.eliminate_zeros()
    measured.sort_indices()
    units = pd.read_csv(rel / "units.tsv", sep="\t", keep_default_na=False)
    uq = units.sort_values("n", ascending=False)
    start = time.time()
    with get_context("fork").Pool(int(os.getenv("WORKERS", 18))) as pool:
        stats = []
        for ii, row in enumerate(
            pool.imap_unordered(
                chunk,
                uq.reset_index(names="Index")
                .apply(lambda row: __import__("types").SimpleNamespace(**row.to_dict()), axis=1)
                .tolist(),
                chunksize=1,
            )
        ):
            stats.append(row)
            if ii % 100 == 0:
                print(ii, sum(x[1] for x in stats), round(time.time() - start, 1), flush=True)
    tab = pd.DataFrame(stats, columns=["unit", "n", "groups", "pre_map", "post_map"])
    assert tab.n.sum() == len(ix)
    tab.to_csv(d / "count_audit.tsv", sep="\t", index=False)
    y = pd.concat(
        [read(dest / (u + ".tsv")) for u in units.unit if (dest / (u + ".tsv")).exists()],
        ignore_index=True,
    )
    assert y.n.astype(int).sum() == len(ix)
    y.to_csv(
        d / "strata.tsv.gz",
        sep="\t",
        index=False,
        compression={"method": "gzip", "compresslevel": 1},
    )
    print("DONE", len(y), y.n.astype(int).sum())
