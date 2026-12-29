from pathlib import Path
from functools import lru_cache
import json, re, csv, io, os, zlib
import numpy as np

P = Path(__file__).resolve().parent
W = P.parent
read = lambda f: json.loads(f.read_text())
R = read(W / "index/catalog.json")["rows"]


def index():
    bulk = read(W / "bulk31/coverage.json")
    sp = read(W / "spatial31/coverage.json")
    out = {k: {"bk": True} for k in bulk}
    for r in R:
        if r["project"] in sp and r["assay"] in ["Spatial RNA", "Spatial protein"]:
            out[str(r["idx"])] = {"sp": True}
    if (P / "matrices.json").is_file():
        for k in read(P / "matrices.json"):
            out.setdefault(k, {})["mx"] = True
    return out


def query(d):
    if d["view"] == "index":
        return index()
    return operation(d)


import mmap
from perstudy import service as sc
from scipy import stats as st
from urllib.parse import urlencode


def integer(d, k, n, default="0"):
    v = int(d.get(k, default))
    if not 0 <= v < n:
        raise ValueError("Choose a listed " + k + ".")
    return v


def meta(d):
    idx = integer(d, "idx", len(R))
    ls = read(P / "matrices.json").get(str(idx), [])
    if not ls:
        raise ValueError("No matrix in this study.")
    k = d.get("key") or ls[0]["key"]
    x = next((t for t in ls if t["key"] == k), None)
    if not x:
        raise ValueError("Choose a matrix for this study.")
    return P / "mat" / k, x


def result(x):
    return [float(i) if np.isfinite(i) else None for i in x]


def fvals(folder, rows):
    off = np.load(folder / "offset.npy", mmap_mode="r")
    with (folder / "names.txt").open("rb") as f:
        with mmap.mmap(f.fileno(), 0, access=mmap.ACCESS_READ) as a:
            for j in rows:
                yield a[off[j] : off[j + 1] - 1].decode()


def choose(folder, q, n):
    if "\n" in q or "\r" in q:
        raise ValueError("Enter one search term.")
    if not q:
        return np.load(folder / "ordered.npy", mmap_mode="r")
    if len(q) > 110:
        raise ValueError("Shorten the search term.")
    off = np.load(folder / "offset.npy", mmap_mode="r")
    with (folder / "names.txt").open("rb") as f:
        with mmap.mmap(f.fileno(), 0, access=mmap.ACCESS_READ) as a:
            rx = re.compile(re.escape(q.encode()), re.I)
            ids = np.fromiter((m.start() for m in rx.finditer(a)), dtype="i8")
    return np.unique(np.searchsorted(off, ids, "right") - 1)


def scmap(d):
    i = integer(d, "id", 260)
    z = P / "maps" / str(i)
    meta = read(z / "meta.json")
    lv = d.get("group", "lineage")
    if lv not in ["lineage", "local", "subtype"]:
        raise ValueError("Unknown cell annotation.")
    if d.get("view") == "leaders":
        return dict(meta=meta, rows=read(z / "leaders.json")[lv])
    genes = sc.parse(d)
    if not genes:
        raise ValueError("Choose at least one measured gene.")
    o = np.load(z / "offset.npy")
    with np.load(z / "bins.npz") as f:
        nb = f["count"]
        mask = f["mask"]
        used = f["used"]
    out = []
    with (z / "values.z").open("rb") as f:
        for g in genes:
            name = sc._GENES[g]
            j, k = o[g : g + 2]
            if j == k:
                out.append(dict(gene=name, n=0))
                continue
            f.seek(j)
            v = zlib.decompress(f.read(k - j))
            a = np.frombuffer(v, "f", len(used))
            hits = np.frombuffer(v, "i", offset=4 * len(used))
            b = nb[mask[:, g].astype(bool)].sum(0)
            n = int(b.sum())
            out.append(
                dict(
                    gene=name,
                    n=n,
                    detected=int(hits.sum()),
                    mean=float(a.sum(dtype="d")) / n,
                    count=b.tolist(),
                    sum=a.tolist(),
                    hits=hits.tolist(),
                )
            )
    return dict(meta=meta, coords=used.tolist(), genes=out)


def pairdata(a, x, y):
    good = np.isfinite(a[x]) & np.isfinite(a[y])
    n = int(good.sum())
    o = dict(shared=n)
    if n >= 4:
        u = a[x, good]
        v = a[y, good]
        if np.ptp(u) > 0 and np.ptp(v) > 0:
            o["r"] = float(np.corrcoef(u, v)[0, 1])
            o["rho"] = float(st.spearmanr(u, v).statistic)
    return o


def status():
    a = read(P / "matrices.json")
    bk = read(W / "bulk31/coverage.json")
    sp = read(W / "spatial31/coverage.json")
    v = read(P / "coverage.json") if (P / "coverage.json").is_file() else {}
    return dict(mx=a, bk=bk, sp=sp, sc=read(W / "extra31/coverage.json"), status=v)


def operation(d):
    v = d["view"]
    if v == "coverage":
        return status()
    if v == "inventory":
        return read(W / "release31/inventory.json")
    if v in ["map", "leaders"]:
        return scmap(d)
    h, r = meta(d)
    f = np.load(h / "matrix.npy", mmap_mode="r")
    m, n = f.shape
    if v == "info":
        t = read(h / "info.json")
        t.update(r)
        if not t["pc_features"]:
            t.update(variance=[], pc=[])
        if t["pc"] and (h / "loading.npy").exists():
            u = np.load(h / "loading.npy")
            ids = np.unique(np.concatenate([np.argsort(-abs(u[:, j]))[:15] for j in [1, 2]]))
            t["loadings"] = [
                dict(row=int(u[i, 0]), feature=s, pc1=float(u[i, 1]), pc2=float(u[i, 2]))
                for i, s in zip(ids, fvals(h, u[ids, 0].astype(int)))
            ]
        return dict(info=t, matrices=read(P / "matrices.json")[str(r["idx"])])
    if v == "rows":
        q = d.get("q", "").strip()
        order = choose(h, q, m)
        off = integer(d, "offset", m + 1)
        ids = order[off : off + 50]
        summary = np.load(h / "stats.npy", mmap_mode="r")
        return dict(
            count=len(order),
            rows=[
                dict(
                    row=int(j),
                    feature=name,
                    **dict(
                        zip(
                            ("measured", "nonzero", "mean", "median", "sd", "q1", "q3"),
                            result(summary[j]),
                        )
                    ),
                )
                for j, name in zip(ids, fvals(h, ids))
            ],
        )
    if v == "trace":
        ids = [integer(d, "x", m)] + ([integer(d, "y", m)] if "y" in d else [])
        return dict(
            features=list(fvals(h, ids)),
            rows=ids,
            values=[result(f[j]) for j in ids],
            pair=pairdata(f, *ids) if len(ids) == 2 else {},
        )
    if v == "contrast":
        if (
            r["unit"] not in ["GSM columns", "samples", "assay columns", "libraries", "runs"]
            or n < 6
        ):
            raise ValueError("A two-group comparison is not available for these columns.")

        def arm(k):
            t = sorted({int(z) - 1 for z in d[k].split(",")})
            if len(t) < 3 or t[0] < 0 or t[-1] >= n:
                raise ValueError("Select at least three different columns per group.")
            return t

        x, y = arm("a"), arm("b")
        if set(x) & set(y):
            raise ValueError("The two groups overlap.")
        ids = list(dict.fromkeys(int(z) - 1 for z in d["rows"].split(",")))
        if len(ids) > 250 or min(ids) < 0 or max(ids) >= m:
            raise ValueError("Select up to 250 measured features.")
        rows = []
        for j, name in zip(ids, fvals(h, ids)):
            a = f[j, x]
            b = f[j, y]
            a = a[np.isfinite(a)]
            b = b[np.isfinite(b)]
            if min(len(a), len(b)) < 3:
                continue
            x1, x2 = float(a.mean()), float(b.mean())
            v1 = a.var(ddof=1) / len(a)
            v2 = b.var(ddof=1) / len(b)
            if v1 + v2 <= 1e-25:
                continue
            df = (v1 + v2) ** 2 / (v1 * v1 / (len(a) - 1) + v2 * v2 / (len(b) - 1))
            se = (v1 + v2) ** 0.5
            w = float(st.t.ppf(0.975, df) * se)
            rows.append(
                dict(
                    row=j + 1,
                    feature=name,
                    na=len(a),
                    nb=len(b),
                    a=x1,
                    b=x2,
                    difference=x1 - x2,
                    lo=x1 - x2 - w,
                    hi=x1 - x2 + w,
                    p=float(2 * st.t.sf(abs(x1 - x2) / se, df)),
                )
            )
        if rows:
            for x, q in zip(rows, st.false_discovery_control([s["p"] for s in rows])):
                x["q"] = float(q)
        return dict(rows=rows)
    raise ValueError("Invalid view.")


def tsv(rows):
    s = io.StringIO()
    writer = csv.writer(s, delimiter="\t", lineterminator="\n")

    def field(x):
        return "'" + x if isinstance(x, str) and x[:1] in ["=", "+", "-", "@"] else x

    for r in rows:
        writer.writerow(map(field, r))
        if s.tell() > 64000:
            yield s.getvalue().encode()
            s.seek(0)
            s.truncate()
    if s.tell():
        yield s.getvalue().encode()


def download(d):
    mime = "text/tab-separated-values"
    if d.get("view") == "map":
        z = scmap(d)

        def data():
            yield ["symbol", "x_bin", "y_bin_from_top", "measured", "detected", "expression_sum"]
            for g in z["genes"]:
                if g["n"]:
                    for i, k in enumerate(z["coords"]):
                        yield [
                            g["gene"],
                            k % 160,
                            k // 160,
                            g["count"][i],
                            g["hits"][i],
                            g["sum"][i],
                        ]

        return "UMAP_" + str(z["meta"]["id"]) + ".tsv", mime, tsv(data())
    h, r = meta(d)
    k = d.get("view", "matrix")
    if k not in ("matrix", "summary", "qc"):
        raise ValueError("Choose matrix, summary or QC.")

    def data():
        t = read(h / "info.json")
        if k == "qc":
            yield ["column", "label", "measured", "nonzero", "median", "mean"] + [
                "PC" + str(i + 1) for i in range(len(t["variance"]) if r["pc_features"] else 0)
            ]
            for j, (lab, a) in enumerate(zip(t["labels"], t["qc"])):
                yield [j + 1, lab, *a] + (t["pc"][j] if r["pc_features"] else [])
            return
        u = np.load(h / ("matrix.npy" if k == "matrix" else "stats.npy"), mmap_mode="r")
        yield ["row", "feature"] + (
            t["labels"]
            if k == "matrix"
            else ["measured", "nonzero", "mean", "median", "sd", "q1", "q3"]
        )
        with (h / "names.txt").open() as f:
            for i, s in enumerate(f):
                yield [i + 1, s.rstrip(), *u[i].tolist()]

    return "HiMOHub_" + r["key"] + "_" + k + ".tsv", mime, tsv(data())
