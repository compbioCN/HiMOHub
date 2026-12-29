"""Verify full accession-specific original source tables and normalized trace at deposited data precision."""

from matrix_check import *


def confirm(i, name, sep):
    meta = M[i]["matrices"][0]
    proj = records[i]["project"]
    (source,) = [v for v in manifest if v["name"] == name and proj in v["projects"].split("|")]
    key = meta["key"]
    x, ids, genes = B.matrix(key)
    with gzip.open(source["path"], "rt", errors="replace") as f:
        data = csv.reader(f, delimiter=sep)
        next(data)
        rows = list(data)
    names = [row[0] for row in rows]
    y = np.array([row[1:] for row in rows], float)
    print(
        proj,
        y.shape,
        x.shape,
        "same symbols in order",
        names == list(ids),
        "all matrix entries equal as float32",
        np.array_equal(y.astype(x.dtype), x),
        flush=True,
    )
    assert np.array_equal(y.astype(x.dtype), x) and names == list(ids)
    if i == "1155":
        assert meta["units"] == "log2(CPM + 1)"
        assert np.all(y >= 0)
        expected = np.log2(1 + y * 1e6 / y.sum(axis=0))
        print("Non-integer values in source counts", np.count_nonzero(y != np.floor(y)))
    else:
        expected = y
    data = B.query({"idx": i, "key": key, "view": "info"})
    xx = B.values(key, data["meta"])[0]
    print("max abs error across analysis matrix", np.nanmax(np.abs(xx - expected)), flush=True)
    z = np.array(B.query({"idx": i, "key": key, "view": "trace", "gene": "S100A8"})["series"][0])
    print(
        "S100A8 max abs error in returned expression",
        np.nanmax(np.abs(z - expected[ids.index("S100A8")])),
        flush=True,
    )
    assert np.allclose(xx, expected, atol=1e-5) and np.allclose(
        z, expected[ids.index("S100A8")], atol=2e-4
    )


if __name__ == "__main__":
    confirm("1155", "GSE294059_RNAseq-human-count.csv.gz", ",")
    confirm("1158", "GSE298999_normalized.txt.gz", "\t")
