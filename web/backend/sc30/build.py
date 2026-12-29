"""Audit named single-cell expression, then compute cell-level Wilcoxon contrasts and BH across measured genes."""

import csv, json, math, os, sys, time, tempfile, traceback
import fcntl
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import ctypes as ct
import numpy as np
from scipy.special import log_ndtr

W = Path(__file__).resolve().parent
H = W.parents[1] / "cellular_landscape/perstudy"
D = W.parents[1] / "reference_atlas/release"
O = W / "stats"
O.mkdir(exist_ok=True)
genes = (H / "genes.txt").read_text().splitlines()
studies = json.loads((H / "studies.json").read_text())
grouping = ["local", "lineage", "subtype"]
assert len(studies) == 260 and sum(x["n"] for x in studies) == 23031807
units = [[] for _ in studies]
r = np.load(D / "analysis_rows.npy", mmap_mode="r")
assert len(r) == 23031807 and (r[1:] > r[:-1]).all()
cursor = 0
with open(H / "units.tsv") as inp:
    for k, u in enumerate(csv.DictReader(inp, delimiter="\t")):
        if int(u["keep"]) > 0:
            i = int(u["id"])
            a, b = int(u["a"]), int(u["b"])
            assert a == cursor and a + int(u["keep"]) == b and studies[i]["project"] == u["project"]
            cursor = b
            units[i].append((k, a, b, int(u["local"])))
assert cursor == len(r)
cover = np.load(H / "cover.npy", mmap_mode="r")
G = len(genes)
assert G == 25870 and len({g.upper() for g in genes}) == G
lib = ct.CDLL(str(W / "rank.so"))
lib.sums.restype = ct.c_int


def ptr(a):
    return ct.c_void_p(a.ctypes.data)


def ptrs(aa):
    return (ct.c_void_p * len(aa))(*[ptr(a) for a in aa])


def base(i):
    s = studies[i]
    f = H / "data" / str(i)
    m = json.loads((f / "info.json").read_text())
    assert m["id"] == i and m["project"] == s["project"] and m["n"] == s["n"]
    n = s["n"]
    fields = m["fields"]
    with np.load(f / "cell.npz") as data:
        rows = data["row"]
        uid = data["unit"]
        assert len(rows) == n
        for k, a, b, o in units[i]:
            assert np.array_equal(rows[o : o + b - a], r[a:b]) and (uid[o : o + b - a] == k).all()
    layout = {}
    with np.load(f / "layout.npz") as data:
        for key in grouping + ["modality"]:
            codes = data[key]
            assert len(codes) == n and np.array_equal(
                np.bincount(codes), [x["n"] for x in fields[key]]
            )
            layout[key] = codes
        assert (
            np.isfinite(data["x"]).all()
            and np.isfinite(data["y"]).all()
            and len(data["x"]) == len(data["y"]) == n
        )
    nnz = 0
    obs = np.zeros(G, dtype="i8")
    pos = obs.copy()
    arrays = [[] for _ in range(3)]
    for k, a, b, o in units[i]:
        for arr, key in zip(arrays, ["ptr", "row", "value"]):
            arr.append(np.load(f / str(k) / (key + ".npy"), mmap_mode="r"))
        p, row, v = (x[-1] for x in arrays)
        assert p.dtype == row.dtype == "int32" and v.dtype == "float32"
        assert (
            len(p) == G + 1
            and p[0] == 0
            and (p[1:] >= p[:-1]).all()
            and p[-1] == len(row) == len(v)
        )
        assert (cover[k] | (p[1:] == p[:-1])).all()
        nnz += len(row)
        obs += cover[k] * (b - a)
        pos += np.diff(p)
    with np.load(f / "genes.npz") as g:
        assert np.array_equal(g["measured"], obs) and np.array_equal(g["detect"], pos)
        assert (obs >= pos).all()
    counts = {x["label"]: x["n"] for x in fields["modality"]}
    assert counts.get("cell", 0) + counts.get("nucleus", 0) == n, counts
    metrics = dict(
        id=i,
        project=s["project"],
        profiles=n,
        cells=counts.get("cell", 0),
        nuclei=counts.get("nucleus", 0),
        units=len(units[i]),
        measured_genes=int(np.sum(obs > 0)),
        shared_genes=int(np.sum(obs == n)),
        detected_genes=int(np.sum(pos > 0)),
        nonzero_values=nnz,
        landmarks=m["landmarks"],
    )
    M = json.loads((f / "markers.json").read_text())
    for key in grouping:
        metrics[key + "_groups"] = len(fields[key])
        metrics[key + "_top_markers"] = len(M[key])
    return metrics, arrays, layout, obs, pos


def calc(i):
    start = time.time()
    f = H / "data" / str(i)
    m, arrays, layout, total, npos = base(i)
    n = m["profiles"]
    L, B, S = [m[k + "_groups"] for k in grouping]
    assert max(L, B, S) < 1024
    tags = np.asarray(
        layout["local"] + (layout["lineage"] << 10) + (layout["subtype"] << 20), dtype="u4"
    )
    offsets = np.array([o for k, a, b, o in units[i]], "i4")
    lengths = np.array([b - a for k, a, b, o in units[i]], "i4")
    lin = np.zeros((G, L + B + S), "d")
    rk = np.zeros_like(lin)
    tau = np.zeros(G, "d")

    def section(ij):
        a, b = map(int, ij)
        err = lib.sums(
            a,
            b,
            len(units[i]),
            *[ptrs(arr) for arr in arrays],
            ptr(offsets),
            ptr(lengths),
            ptr(tags),
            int(npos[a:b].max()),
            L,
            L + B,
            L + B + S,
            ptr(lin),
            ptr(rk),
            ptr(tau),
        )
        if err:
            raise ValueError((i, err))

    nt = min(5, max(1, m["nonzero_values"] // 230000000))
    if nt > 1:
        ix = np.linspace(0, G, nt * 4 + 1, dtype=int)
        with ThreadPoolExecutor(nt) as jobs:
            list(jobs.map(section, zip(ix, ix[1:])))
    else:
        section((0, G))
    arrays.clear()
    N = total.astype("d")
    Z = (total - npos).astype("d")
    tie = tau + Z**3 - Z
    factor = np.maximum((N + 1 - tie / np.maximum(1, N * (N - 1))) / 12, 0)
    # Keep precision even when millions of profiles drive the P value below the double range.
    cursor = 0
    for key in grouping:
        k = m[key + "_groups"]
        sl = slice(cursor, cursor + k)
        cursor += k
        rr = rk[:, sl]
        raw = lin[:, sl]
        with np.load(f / (key + "_agg.npz")) as ag:
            obs = ag["n"]
            det = ag["p"]
            assert np.array_equal(obs.sum(1), total) and np.array_equal(det.sum(1), npos)
            assert np.array_equal(rr.sum(1), npos.astype("d") ** 2)
            assert np.array_equal(raw > 0, det > 0)
            assert (obs >= det).all() and (det >= 0).all()
            assert np.isfinite(ag["s"]).all()
        cmp = N[:, None] - obs
        lr = np.log2(
            (1 + raw / np.maximum(1, obs)) / (1 + (raw.sum(1)[:, None] - raw) / np.maximum(1, cmp))
        )
        z = (rr + det * Z[:, None] - obs * npos[:, None]) * 0.5
        valid = (obs >= 5) & (cmp >= 5)
        den = np.sqrt(factor[:, None] * obs * cmp)
        z = np.divide(z, den, out=np.zeros_like(z), where=den > 0)
        assert np.isfinite(z).all() and np.isfinite(lr).all()
        assert np.allclose(raw.sum(1), lin[:, :L].sum(1))
        lp = np.maximum(0, -(log_ndtr(-np.abs(z)) + np.log(2)) / np.log(10))
        out = np.full((k, 4, G), np.nan, "f")
        for j in range(k):
            vi = np.flatnonzero(valid[:, j])
            if not len(vi):
                continue
            vi = vi[np.argsort(-lp[vi, j], kind="stable")]
            x = lp[vi, j]
            lq = np.maximum.accumulate((x - np.log10(len(x) / np.arange(1, len(x) + 1)))[::-1])[
                ::-1
            ]
            out[j, 0, vi] = z[vi, j]
            out[j, 1, vi] = lr[vi, j]
            out[j, 2, vi] = x
            out[j, 3, vi] = lq
        m[key + "_tested_groups"] = int(np.any(valid, axis=0).sum())
        m[key + "_tests"] = int(valid.sum())
        tmp = O / (str(i) + "_" + key + ".part")
        with tmp.open("wb") as fp:
            np.save(fp, out)
        tmp.replace(tmp.with_suffix(".npy"))
        del out
    m["seconds"] = round(time.time() - start, 2)
    fp = O / f"{i}.part"
    fp.write_text(json.dumps(m))
    fp.replace(O / f"{i}.json")
    return m


def worker(i):
    try:
        if (O / f"{i}.json").is_file():
            return json.loads((O / f"{i}.json").read_text())
        return calc(i)
    except Exception:
        traceback.print_exc()
        return None


def publish(data):
    fp = W / "coverage.part"
    with fp.open("w") as f:
        out = csv.DictWriter(f, fieldnames=list(data[0]), delimiter="\t", lineterminator="\n")
        out.writeheader()
        out.writerows(sorted(data, key=lambda x: x["id"]))
    fp.replace(W / "coverage.tsv")


if __name__ == "__main__":
    os.umask(0o077)
    fd = open(W / "build.lock", "a")
    fcntl.flock(fd, fcntl.LOCK_EX | fcntl.LOCK_NB)
    if sys.argv[1] == "audit":
        data = []
        for i in range(260):
            row = base(i)[0]
            data.append(row)
        print(sum(m["cells"] for m in data), sum(m["nuclei"] for m in data))
        with open(W / "input_coverage.tsv", "w") as fh:
            tsv = csv.DictWriter(fh, fieldnames=list(data[0]), delimiter="\t", lineterminator="\n")
            tsv.writeheader()
            tsv.writerows(data)
    elif sys.argv[1] == "build":
        import multiprocessing as mp

        items = sorted(
            range(260),
            key=lambda i: -sum(
                (H / "data" / str(i) / str(k) / "row.npy").stat().st_size for k, *rest in units[i]
            ),
        )
        # Start representative public accessions while the largest projects run in parallel.
        top = [0, 81, 24, 102]
        items = top + [i for i in items if i not in top]
        data = []
        with mp.get_context("fork").Pool(int(sys.argv[2]), maxtasksperchild=24) as pool:
            for m in pool.imap_unordered(worker, items):
                if m is None:
                    continue
                data.append(m)
                publish(data)
                print(len(data), m["id"], m["profiles"], m["seconds"], time.ctime(), flush=True)
        assert len(data) == 260
        assert (
            sum(m["cells"] for m in data) == 18770949 and sum(m["nuclei"] for m in data) == 4260858
        )
    else:
        print(calc(int(sys.argv[1])))
