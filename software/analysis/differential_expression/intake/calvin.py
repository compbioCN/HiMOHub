from ingest import *
import struct


def extract(r, inspect=False):
    with gzip.open(r.path, "rb") as z:

        def u():
            return int.from_bytes(z.read(4), "big")

        def text():
            n = u()
            assert 0 < n < 1000
            return z.read(n * 2).decode("utf-16be")

        assert z.read(2) == b";\x01"
        assert u() == 1
        off = u()
        assert off < 1000000
        z.seek(off)
        u()
        first = u()
        nsets = u()
        group = text()
        z.seek(first)
        pointer = u()
        u()
        name = text()
        params = u()
        assert params == 0
        NC = u()
        cols = [(text(), z.read(1)[0], u()) for _ in range(NC)]
        n = u()
        w = sum(c[2] for c in cols)
        if inspect:
            z.seek(pointer)
            print(r.idx, pointer, group, nsets, name, cols, n, z.read(w)[:60])
            return
        assert nsets == 1 and 0 < n < 5000000 and 0 < w < 512
        assert cols[0][1] == 7 and "quant" in cols[1][0].lower() and cols[1][1:] == (6, 4)
        width = cols[0][2] - 4
        z.seek(pointer)
        buf = z.read(n * w)
        assert len(buf) == n * w
        ids = np.ndarray((n,), dtype=f"|S{width}", buffer=buf, offset=4, strides=(w,))
        size = np.ndarray((n,), dtype=">i4", buffer=buf, offset=0, strides=(w,))
        assert size.min() > 0 and size.max() <= width
        y = np.ndarray((n,), dtype=">f", buffer=buf, offset=width + 4, strides=(w,)).astype(
            "float64"
        )
        assert np.isfinite(y).all() and np.max(np.abs(y)) < 1e10
        ids = ids.astype("<U" + str(width))
        assert np.all(np.char.str_len(ids) <= size) and np.all(ids != "")
        method = "Native Calvin CHP quantification per probe set. Detection P values excluded."
        note = (
            "Affymetrix "
            + name
            + " dataset. "
            + str(n)
            + " rows. "
            + cols[0][0]
            + ", "
            + cols[1][0]
            + "."
        )
        key = f"{r.idx}_{r.file_id[:16]}"
        np.savez_compressed(
            here / "detail" / (key + ".npz"),
            feature=ids,
            n=np.ones(n, dtype="int32"),
            mean=y,
            minimum=y,
            maximum=y,
            sd_population=np.zeros(n),
        )
        top = ", ".join(ids[j] + " (" + format(y[j], ".4g") + ")" for j in np.argsort(-y)[:3])
        obj = dict(
            idx=int(r.idx),
            assay=r.assay,
            project=r.project,
            source=r.name,
            features=int(n),
            columns=1,
            top=top,
            observed=int(n),
            file_id=r.file_id,
            key=key,
            selection=note,
            kind="Array probe set signals",
            method="Native Calvin CHP quantification per probe set. Detection P values excluded.",
        )
        savejs(here / "record" / (key + ".json"), obj)
        return obj


if __name__ == "__main__":
    d = files().query("category=='result' and not excluded and ext=='chp'")
    if "test" in sys.argv:
        for r in d.drop_duplicates("idx").itertuples():
            try:
                extract(r, True)
            except Exception as x:
                print("NO", r.idx, str(x))
    else:
        with ThreadPoolExecutor(2) as p:
            list(
                p.map(
                    lambda r: job(r, extract),
                    d.assign(seq=d.groupby("idx").cumcount())
                    .sort_values(["seq", "expected_bytes"])
                    .itertuples(),
                )
            )
