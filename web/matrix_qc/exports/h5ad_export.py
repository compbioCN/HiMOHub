from common import *
import h5py, gzip


def export(i):
    data = HERE / "h5ad" / f"{i}.h5ad"
    stamp = data.with_suffix(".ready")
    report = HERE / "audit" / f"ad{i}.json"
    side = HERE / f"cells/{i}.tsv.gz"
    orig = BASE / "h5ad" / data.name
    old, new, g = previous(i), labels(i), load(i)
    if report.is_file():
        entry = json.loads(report.read_bytes())
        if (
            entry["digest"] == digest(i)
            and side.is_file()
            and stamp.is_file()
            and int(stamp.read_text()) == data.stat().st_size
        ):
            return
    assert os.environ.get("TEST_ONLY") == "1" or not (HERE / "release.json").exists()
    assert not data.samefile(orig)
    with (
        h5py.File(data, "r+" if os.environ.get("TEST_ONLY") != "1" else "r") as h,
        h5py.File(orig, "r") as origin,
    ):
        assert origin["obs/local/categories"].asstr()[:].tolist() == old
        assert np.array_equal(g, h["obs/local/codes"][:]) and np.array_equal(
            g, origin["obs/local/codes"][:]
        )
        assert np.array_equal(h["X"].attrs["shape"], origin["X"].attrs["shape"])
        for key in ["lineage", "subtype"]:
            assert np.array_equal(h[f"obs/{key}/codes"][:], origin[f"obs/{key}/codes"][:])
            assert np.array_equal(h[f"obs/{key}/categories"][:], origin[f"obs/{key}/categories"][:])
        ids = h["obs/_index"][:].tolist()
        assert all(row == (f"HIM{i:03d}-C{j + 1:07d}").encode() for j, row in enumerate(ids))
        if os.environ.get("TEST_ONLY") == "1":
            return
        assert not (HERE / "release.json").exists()
        if stamp.exists():
            stamp.unlink()
        h["obs/local/categories"][:] = new
    with h5py.File(data, "r") as check:
        assert (
            np.array_equal(g, check["obs/local/codes"][:])
            and check["obs/local/categories"].asstr()[:].tolist() == new
        )
    suffixes = [f"\tL{j + 1}\t{x}\t{old[j]}\n".encode() for j, x in enumerate(new)]
    tmp = side.with_suffix(".tmp")
    header = b"cell\tcode\tlocal\tlocal_previous\n"
    with (
        tmp.open("wb") as target,
        gzip.GzipFile(fileobj=target, filename="", mode="wb", compresslevel=2, mtime=0) as out,
    ):
        out.write(header)
        for start in range(0, len(ids), 8192):
            out.write(
                b"".join(
                    cell + suffixes[k]
                    for cell, k in zip(ids[start : start + 8192], g[start : start + 8192])
                )
            )
    with gzip.open(tmp, "rb") as stream:
        assert next(stream) == header
        for cell, k in zip(ids, g):
            assert next(stream) == cell + suffixes[k]
        assert stream.read() == b""
    tmp.replace(side)
    stamp.write_text(str(data.stat().st_size))
    atomic(
        report,
        dict(
            id=i,
            profiles=len(g),
            clusters=len(new),
            digest=digest(i),
            bytes=data.stat().st_size,
            sidecar_bytes=side.stat().st_size,
        ),
    )


if __name__ == "__main__":
    selected()
    run(export, list(map(int, sys.argv[1:])) or sorted(range(260), key=lambda i: -info(i)["n"]), 8)
