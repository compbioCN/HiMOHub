"""Registry-local expression workbench. All file keys must match a prevalidated index entry."""

from bulk31.core import *
from functools import lru_cache
from threading import BoundedSemaphore
import warnings

LOCK = BoundedSemaphore(2)


def qc_path(k, suffix):
    return D / (k + suffix)


def score_path(k):
    return D / (k + ".score.npy")


@lru_cache(maxsize=2)
def index(t):
    return json.loads((W / "index.json").read_text())


@lru_cache(maxsize=1)
def defs():
    return json.loads((W / "terms.json").read_text())


def resolve(d):
    r = index((W / "index.json").stat().st_mtime_ns).get(str(d.get("idx")))
    if not r or not (r["matrices"] or r["comparisons"]):
        raise ValueError("Select an indexed bulk project with measured expression.")
    if not r["matrices"]:
        if d.get("view", "info") not in ("info", "de", "pathways") or d.get("de") == "custom":
            raise ValueError("Only deposited comparisons are available.")
        return r, "", {"idx": r["idx"], "fields": {}, "samples": [], "comparisons": []}
    key = d.get("key", "")
    a = next(
        (x for x in r["matrices"] if key in (x["key"], x["key"].replace("m", "pr", 1))),
        r["matrices"][0],
    )
    k = a["key"]
    return r, k, json.loads((D / (k + ".json")).read_text())


def values(k, m, raw=False):
    x, ids, genes = matrix(k)
    if m["transformed"] and not raw:
        x = np.load(D / (k + ".npy"), mmap_mode="r")
    return x, ids, genes


def trace(k, m, d):
    x, ids, genes = values(k, m)
    s = m["samples"]
    z = []
    labs = []
    counts = []
    for arg in ["gene", "gene2"]:
        g = d.get(arg, "").strip().upper()
        if not g:
            continue
        if g.startswith("SET."):
            a = int(g[4:])
            if not 0 <= a < len(m["scores"]):
                raise ValueError("Unknown gene set.")
            rec = m["scores"][a]
            z.append(np.load(score_path(k), mmap_mode="r")[a])
            labs.append(rec["name"])
            counts.append(len(rec["genes"]))
            continue
        h = [j for j, v in enumerate(genes) if v.upper() == g] or [
            j for j, v in enumerate(ids) if v.upper() == g
        ]
        if not h:
            raise ValueError("No measured gene or feature matches " + g[:64] + ".")
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            z.append(np.nanmedian(np.asarray(x[h], dtype="f8"), axis=0))
            mapped = genes[h[0]]
            label = (
                mapped
                if mapped and mapped.upper() == g
                else (mapped + " · " if mapped else "") + ids[h[0]]
            )
            labs.append(label)
            counts.append(len(h))
    if not z:
        raise ValueError("Enter a gene, feature or score.")
    r = dict(labels=labs, counts=counts, series=[list(map(tag, v)) for v in z])
    if len(z) == 2:
        use = np.isfinite(z).all(0)
        r["n"] = int(use.sum())
        if r["n"] >= 3:
            rho, p = stats.spearmanr(z[0][use], z[1][use])
            r.update(rho=tag(rho), p=tag(p))
    return r


def gene_data(c):
    key = c["key"]
    if "matrix" in c:
        k = c["matrix"]
        x, ids, g = matrix(k)
        y = np.load(D / (key + ".de.npy"))
        i = y[:, 0].astype(int)
        return np.array(g)[i], np.array(ids)[i], y[:, 1:]
    with np.load((W / "tests" if c.get("imported") else P / "cache") / (key + ".npz")) as a:
        g = a["gene"].astype(str)
        return (
            g,
            a["feature"].astype(str) if "feature" in a else g,
            np.column_stack([a[col] for col in ("effect", "lo", "hi", "p", "q")]),
        )


def custom(k, m, d):
    fld = d.get("field", "")
    a = d.get("a", "")
    b = d.get("b", "")
    if fld not in m["fields"] or a == b or a not in m["fields"][fld] or b not in m["fields"][fld]:
        raise ValueError("Choose two different observed groups.")
    i, j, pair = validgroups(
        [{fld: v.get(fld), "donor": v.get("donor")} for v in m["samples"]], fld, a, b
    )
    x, ids, g = values(k, m)
    parts = []
    for start in range(0, len(x), 2048):
        y = diff(x[start : start + 2048], i, j, pair)
        y[:, 0] += start
        parts.append(y)
    y = np.vstack(parts)
    ii = y[:, 0].astype(int)
    if not len(ii):
        raise ValueError("Insufficient variation or replication to test these groups.")
    y[:, 5] = stats.false_discovery_control(y[:, 4])
    meta = dict(
        name=a + " vs " + b,
        method="Paired t test" if pair else "Welch t test",
        case=len(i),
        ref=len(j),
        scale=m["units"],
        unit="pair" if pair else "sample",
    )
    return (np.array(g)[ii], np.array(ids)[ii], y[:, 1:]), meta


def tab(r, k, m, d):
    view = d.get("view")
    if view == "features":
        x, id, g = values(k, m)
        b = np.load(qc_path(k, ".stat.npy"), mmap_mode="r")
        if m.get("gene_level"):
            return (
                ["Gene", "Source ID", "Mean", "SD", "Measured"],
                np.array(g),
                np.array(id),
                b,
                np.where(np.array(g) != "", -b[:, 1], np.inf),
                {},
            )
        return (
            ["Feature", "Gene", "Mean", "SD", "Measured"],
            np.array(id),
            np.array(g),
            b,
            -b[:, 1],
            {},
        )
    if view == "loadings":
        if not m["pcs"]:
            raise ValueError("PCA is not available for this matrix.")
        x, id, g = values(k, m)
        with np.load(qc_path(k, ".pca.npz")) as a:
            i = a["rows"]
            b = a["loading"]
        return (
            ["Feature", "Gene"] + ["PC" + str(j + 1) for j in range(b.shape[1])],
            np.array(id)[i],
            np.array(g)[i],
            b,
            -abs(b[:, 0]),
            {},
        )
    key = d.get("de", "")
    if key == "custom":
        with LOCK:
            record, meta = custom(k, m, d)
    else:
        meta = next((u for u in r["comparisons"] if u["key"] == key), None)
        if not meta:
            raise ValueError("Unknown comparison.")
    if view == "pathways":
        if key == "custom":
            from bulk31.sets import enrich

            g, id, b = record
            with LOCK:
                y = enrich(g, b[:, 0], b[:, 3], b[:, 4])
        else:
            y = np.load(W / "tests" / (key + ".npy"), mmap_mode="r")
        lib = defs()
        left = np.array([lib[int(i)][0] for i in y[:, 0]], dtype=str)
        right = np.array([lib[int(i)][1] for i in y[:, 0]], dtype=str)
        b = y[:, 1:]
        sort = b[:, 5] if d.get("rank") == "ora" else b[:, 2]
        return (
            [
                "Library",
                "Pathway",
                "Genes",
                "Rank r",
                "Rank P",
                "Rank FDR",
                "Hits",
                "ORA P",
                "ORA FDR",
            ],
            left,
            right,
            b,
            sort,
            meta,
        )
    if view != "de":
        raise ValueError("Unknown results view.")
    g, id, b = record if key == "custom" else gene_data(meta)
    return (
        ["Gene", "Feature", "Difference", "CI low", "CI high", "P", "FDR"],
        g,
        id,
        b,
        b[:, 3] if np.isfinite(b[:, 3]).any() else -np.abs(b[:, 0]),
        meta,
    )


def table(r, k, m, d, full=False):
    cols, l, r, b, sort, meta = tab(r, k, m, d)
    q = d.get("term", "").strip().upper()
    lib = d.get("library", "")
    ix = np.argsort(sort, kind="stable")
    n = len(ix)
    if q:
        ix = np.array([j for j in ix if q in l[j].upper() or q in r[j].upper()], dtype=int)
    if lib and cols[0] == "Library":
        ix = ix[l[ix] == lib]

    def rows(a):
        for j in a:
            yield [str(l[j]), str(r[j])] + list(map(tag, b[j]))

    if full:
        return cols, rows(ix)
    off = max(int(d.get("offset", 0)), 0)
    return dict(
        columns=cols, total=n, n=len(ix), meta=meta, offset=off, rows=list(rows(ix[off : off + 30]))
    )


def query(d):
    r, k, m = resolve(d)
    v = d.get("view", "info")
    if v == "info":
        m.pop("file", None)
        return dict(**r, meta=m, libraries=list(dict.fromkeys(v[0] for v in defs())))
    if v == "trace":
        return trace(k, m, d)
    return table(r, k, m, d)


def export(cols, rows):
    def scalar(x):
        if x is None:
            return ""
        if isinstance(x, (float, int)):
            return str(x)
        z = str(x).replace("\t", " ").replace("\n", " ").replace("\r", " ")
        return "'" + z if z.startswith(("=", "+", "-", "@")) else z

    yield ("\t".join(map(scalar, cols)) + "\n").encode()
    buf = []
    for j, row in enumerate(rows):
        buf.append("\t".join(map(scalar, row)) + "\n")
        if len(buf) >= 128:
            yield "".join(buf).encode()
            buf = []
    if buf:
        yield "".join(buf).encode()


def download(d):
    r, k, m = resolve(d)
    v = d.get("view", "matrix")
    s = m["samples"]
    units = [x["id"] for x in s]
    if v in ("matrix", "source"):
        x, ids, g = values(k, m, v == "source")
        cols = ["Feature", "Gene"] + units
        rows = ([i, j] + list(map(tag, y)) for i, j, y in zip(ids, g, x))
    elif v == "samples":
        fields = list(dict.fromkeys(["id", "donor"] + list(m["fields"]) + ["observed"]))
        cols = fields + ["PC" + str(j + 1) for j in range(len(m["pcs"]))]
        rows = ([r.get(k) for k in fields] + r.get("pc", [None] * len(m["pcs"])) for r in s)
    elif v == "scores":
        x = np.load(score_path(k), mmap_mode="r")
        cols = ["Library", "Name", "Mapped genes", "Total genes"] + units
        rows = (
            [r["library"], r["name"], "|".join(r["genes"]), r["total"]] + list(map(tag, y))
            for r, y in zip(m["scores"], x)
        )
    elif v == "trace":
        z = trace(k, m, d)
        fields = ["id", "donor"] + list(m["fields"])
        cols = fields + z["labels"]
        rows = ([r.get(f) for f in fields] + list(y) for r, y in zip(s, zip(*z["series"])))
    else:
        cols, rows = table(r, k, m, d, True)
        if v in ("de", "pathways") and d.get("de") != "custom":
            k = d["de"]
    return (
        f"HiMOHub-{m['idx']}-{k}-{v}.tsv",
        "text/tab-separated-values; charset=utf-8",
        export(cols, rows),
    )
