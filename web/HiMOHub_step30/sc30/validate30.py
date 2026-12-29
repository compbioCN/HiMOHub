"""Independently compare marker scores to SciPy and the downloads to the stored matrices."""

from pathlib import Path
import csv, json, zipfile, io, tempfile, sys
import numpy as np
from scipy import stats
from concurrent.futures import ThreadPoolExecutor
import sc_service30 as api

W = api.W


def check(meta):
    i = meta["id"]
    assert api.query(dict(view="genes", id=i))["total"] == meta["measured_genes"]
    vals = []
    tests = 0
    bhchecked = 0
    for g in api.GROUPS:
        stat = np.load(api.OUT / f"{i}_{g}.npy", mmap_mode="r")
        assert stat.shape == (meta[g + "_groups"], 4, 25870)
        valid = np.isfinite(stat[:, 0])
        assert (
            valid.sum() == meta[g + "_tests"] and valid.any(1).sum() == meta[g + "_tested_groups"]
        )
        assert np.array_equal(np.isfinite(stat[:, 1]), valid & (api.MAX_FEATURES[i] <= 1))
        assert np.array_equal(np.isfinite(stat[:, 2]), valid)
        assert np.array_equal(np.isfinite(stat[:, 3]), valid)
        assert np.all(stat[:, 3][valid] >= -1e-6) and np.all(
            stat[:, 3][valid] <= stat[:, 2][valid] + 1e-6
        )
        j = int(np.argmax(valid.sum(1)))
        row = stat[j]
        if not valid[j].any():
            assert api.query(dict(view="markers", id=i, group=g, index=j))["total"] == 0
            continue
        bhchecked += 1
        q = stats.false_discovery_control(10.0 ** (-row[2, valid[j]].astype("d")))
        diff = float(np.max(np.abs(q - 10.0 ** (-row[3, valid[j]].astype("d")))))
        assert diff < 2e-6, diff
        tests += int(valid.sum())
        a = dict(view="markers", id=i, group=g, index=j)
        obj = api.query(dict(a, limit=3, direction="all"))
        assert obj["tested"] == obj["total"] == int(valid[j].sum())
        assert len(obj["rows"]) == 3
        json.dumps(obj, allow_nan=False)
        if (i % 17 == 0 or i in (24, 81, 85, 102, 180, 25)) and i < 260:
            with np.load(api.base.path(i) / "layout.npz") as f:
                target = f[g] == j
            for example in [
                obj["rows"][0]["gene"],
                api.GENES[
                    np.flatnonzero(valid[j] & (np.abs(row[0]) > 0.2) & (np.abs(row[0]) < 7))[0]
                ],
            ]:
                ix = api.base._GENEMAP[example]
                v = api.base.values(i, [ix])[:, 0].astype("d")
                x = v[target & np.isfinite(v)]
                y = v[~target & np.isfinite(v)]
                result = stats.mannwhitneyu(x, y, method="asymptotic", use_continuity=False)
                dz = abs(result.pvalue - 10.0 ** (-float(row[2, ix])))
                assert dz < 1e-6, (i, g, example, dz)
                if np.isfinite(row[1, ix]):
                    fc = np.log2(
                        (1 + np.expm1(x.astype("d")).mean()) / (1 + np.expm1(y.astype("d")).mean())
                    )
                    assert abs(float(row[1, ix]) - fc) < 1e-5
                vals.append(dz)
    return dict(
        id=i,
        tests=tests,
        bh_groups=bhchecked,
        wilcoxon_checks=len(vals),
        max_delta=max(vals, default=0.0),
    )


def check_archive(i):
    import read_matrix

    f, mime, it = api.download(dict(view="matrix", id=i))
    data = io.BytesIO(b"".join(it))
    z = zipfile.ZipFile(data)
    assert z.testzip() is None
    with tempfile.TemporaryDirectory(dir=W) as tmp:
        z.extractall(tmp)
        root = Path(tmp) / f"HiMOHub_{i}"
        units = list(read_matrix.matrices(root))
        assert sum(m.shape[0] for _, m, *_ in units) == api.AUDIT[i]["profiles"]
        assert sum(m.nnz for _, m, *_ in units) == api.AUDIT[i]["nonzero_values"]
    f, mime, it = api.download(dict(view="cells", gene="S100A8,LYZ", id=i))
    data = io.StringIO(b"".join(it).decode())
    table = list(csv.DictReader(data, delimiter="\t"))
    assert len(table) == api.AUDIT[i]["profiles"]
    assert len({row["cell"] for row in table}) == len(table)
    x = api.base.values(i, [api.base._GENEMAP["LYZ"]])[:, 0]
    np.testing.assert_allclose(
        np.array([float(r["LYZ"]) if r["LYZ"] != "NA" else np.nan for r in table]), x, rtol=1e-7
    )
    f, mime, it = api.download(dict(view="markers", id=i, direction="all"))
    rows = list(csv.DictReader(io.StringIO(b"".join(it).decode()), delimiter="\t"))
    assert len(rows) == api.query(dict(view="markers", id=i))["tested"]


if __name__ == "__main__":
    check_archive(180)
    for args in [
        dict(id=-1),
        dict(id="../../"),
        dict(id=260),
        dict(id=0, index=-10),
        dict(id=0, sort="?"),
        dict(id=0, group=".."),
        dict(id=0, q="nan"),
    ]:
        try:
            api.query(dict(view="markers", **args))
            raise AssertionError(args)
        except ValueError:
            pass
    with ThreadPoolExecutor(4) as pool:
        data = list(pool.map(check, api.AUDIT))
    with (W / "marker_checks.tsv").open("w") as f:
        wt = csv.DictWriter(f, fieldnames=data[0].keys(), delimiter="\t", lineterminator="\n")
        wt.writeheader()
        wt.writerows(data)
    print(
        len(data),
        sum(v["tests"] for v in data),
        sum(v["wilcoxon_checks"] for v in data),
        max(v["max_delta"] for v in data),
    )
