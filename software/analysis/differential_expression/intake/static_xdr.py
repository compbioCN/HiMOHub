"""Read named numeric matrices in selected public R XDR files without evaluating R objects."""

from ingest import *
import struct


def readvec(b, i):
    assert i > 0 and b[i : i + 4] in [b"\x00\x00\x02\x0e", b"\x00\x00\x02\x0d"]
    u = lambda j: struct.unpack_from(">I", b, j)[0]
    f = bool(b[i + 3] == 14)
    n = u(i + 4)
    assert 3 < n < 100000000
    j = i + 8 + n * (8 if f else 4)
    if b[j + 16 : j + 19] == b"dim":
        assert b[j + 19 : j + 27] == b"\0\0\0\r\0\0\0\x02" and b[j + 51 : j + 59] == b"dimnames"
        nr, nc = u(j + 27), u(j + 31)
        q = j + 59
    else:
        assert b[j + 8 : j + 16] == b"\0\0\0\r\0\0\0\x02"
        nr, nc = u(j + 16), u(j + 20)
        q = j + 32
    assert n == nr * nc and u(q) == 19 and u(q + 4) == 2 and u(q + 8) == 16 and u(q + 12) == nr
    ids = []
    p = q + 16
    for a in range(nr):
        assert b[p + 3] == 9
        length = u(p + 4)
        assert 0 < length < 400
        ids.append(b[p + 8 : p + 8 + length].decode())
        p += 8 + length
    assert u(p) == 16 and u(p + 4) == nc
    z = np.frombuffer(b, ">f8" if f else ">i4", n, i + 8).reshape(nc, nr).T
    if not f:
        z = z.astype(float)
        z[z == -2147483648] = np.nan
    return ids, z


def profile(r):
    b = gzip.open(r.path, "rb").read()
    if b.startswith(b"\x1f\x8b"):
        b = gzip.decompress(b)
    assert b.startswith((b"X\n", b"RDX2\nX\n", b"RDX3\nX\n"))
    if r.idx == 688:
        pos = b.index(b"\x00\x00\x00\x06assays")
        names, z = readvec(b, b.index(b"\x00\x00\x02\x0d", pos))
        assert b"\0\0\0\x10\0\0\0\x06\0\x04\0\x09\0\0\0\x06counts" in b[pos:]
        assert z.shape == (18341, 632) and names[0].startswith("ENSG") and z.min() >= 0
        kind = "RNA count means"
        note = "First assay, named counts, before outlier replacements. Measurement columns are deposited libraries."
    elif r.idx in (750, 751, 770):
        g, x = readvec(b, b.index(b"\0\0\0\1G\0\0\2") + 5)
        h, y = readvec(b, b.index(b"\0\0\0\1R\0\0\2") + 5)
        assert g == h and x.shape == y.shape
        names = ["G " + i for i in g] + ["R " + i for i in h]
        z = np.vstack([x, y])
        kind = "Dual-channel array intensities"
        note = "Green and red signals per feature, kept separate. Labels are deposited row IDs. Background channels excluded."
    elif r.idx in (752, 753, 769, 1511):
        names, z = readvec(b, b.index(b"exprs\0\0\2") + 5)
        kind = "Array feature intensities"
        note = (
            "exprs matrix. Labels identify array elements by source row ID, without gene mapping."
        )
    elif r.idx == 537:
        assert b"Count" in b[:65] or b"count" in b[:65]
        names, z = readvec(b, b.index(b"\0\0\x02\x0e"))
        kind = "RNA count means"
        note = "Submitted gene-by-sample count matrix."
    elif r.idx == 704:
        assert b"txi." in b[:56] and b"abundance" in b[-300:]
        names, z = readvec(b, b.index(b"\0\0\x02\x0e"))
        kind = "Transcript abundance means"
        note = "First tximport matrix (abundance). Deposited feature names."
    return accept(
        r,
        names,
        z,
        kind,
        "Mean on the deposited scale. Matrix dimensions, feature and column index lengths verified in serialized XDR.",
        note,
    )


if __name__ == "__main__":
    d = files().query(
        "category=='result' and not excluded and idx in (750,751,770,752,753,769,1511,537,704,688)"
    )
    for r in d.sort_values("expected_bytes").itertuples():
        job(r, profile)
