"""Anonymous analysis-unit matrices for the released bulk comparisons."""

from pathlib import Path
import json, csv, re, math, gzip, zlib, io, itertools
from functools import lru_cache
import numpy as np
from scipy import stats

W = Path(__file__).resolve().parent
B = W / "bulk"
CACHE = W.parents[1] / "cellular_landscape/omics/cache"
INDEX = json.loads((B / "manifest.json").read_text())


def key_of(a):
    key = a.get("key", "")
    if key not in INDEX:
        raise ValueError("This analysis has no expression matrix linked to this comparison.")
    return key


@lru_cache(maxsize=32)
def arrays(key):
    genes = (B / (key + ".genes")).read_text().splitlines()
    return (
        genes,
        {g.upper(): j for j, g in enumerate(genes)},
        np.load(B / (key + ".npy"), mmap_mode="r"),
    )


def choose(a, key):
    genes, loc, y = arrays(key)
    req = [x.strip().upper() for x in re.split(r"[,;\s]+", a.get("gene", "").strip()) if x]
    if len(req) > 2 or len(set(req)) < len(req):
        raise ValueError("Choose one gene or two different genes.")
    if not req:
        req = [
            next(
                (g for g in ("S100A8", "ISG15", "CXCL9", "HLA-DRA", "IL1B", "CD3D") if g in loc),
                genes[0].upper(),
            )
        ]
    if any(x not in loc for x in req):
        raise ValueError(
            "Gene not measured or filtered from this matrix: "
            + ", ".join(x[:40] for x in req if x not in loc)
        )
    order = [loc[x] for x in req]
    return [genes[x] for x in order], y[order]


def samples(m):
    return ["R%04d" % (i + 1) for i in range(m["n_reference"])] + [
        "C%04d" % (i + 1) for i in range(m["n_case"])
    ]


def arms(m):
    return ["reference"] * m["n_reference"] + ["case"] * m["n_case"]


def effect(key, genes):
    out = {}
    with np.load(CACHE / (key + ".npz"), allow_pickle=False) as data:
        genes0 = data["gene"]
        for g in genes:
            ix = np.flatnonzero(genes0 == (g.encode() if genes0.dtype.kind == "S" else g))
            if len(ix):
                out[g] = {
                    col: float(data[col][ix[0]])
                    for col in ["effect", "lo", "hi", "p", "q"]
                    if np.isfinite(data[col][ix[0]])
                }
    return out


def _corr(u, v):
    n = len(u)
    if len(u) < 3 or not np.ptp(u) or not np.ptp(v):
        return dict(
            n=n, rho=None, p=None, method="Insufficient variation or fewer than three units"
        )
    if n >= 30:
        rho, p = stats.spearmanr(u, v)
        return dict(n=n, rho=float(rho), p=float(p), method="Asymptotic")
    a = stats.rankdata(u)
    a -= a.mean()
    b = stats.rankdata(v)
    b -= b.mean()
    value = float(a @ b)
    rho = value / math.sqrt(float((a @ a) * (b @ b)))
    if n <= 7:
        null = np.array(list(itertools.permutations(b))) @ a
        return dict(
            n=n, rho=rho, p=float((np.abs(null) >= abs(value)).mean()), method="Exact permutation"
        )
    rng = np.random.default_rng(13107)
    null = rng.permuted(np.broadcast_to(b, (9999, n)), axis=1) @ a
    return dict(
        n=n,
        rho=rho,
        p=(1 + int((np.abs(null) >= abs(value)).sum())) / 10000,
        method="9,999 permutations",
    )


def _box(x):
    a, b, c = np.quantile(x, [0.25, 0.5, 0.75])
    span = 1.5 * (c - a)
    return dict(
        median=float(b),
        lower=float(a),
        upper=float(c),
        low=float(x[x >= a - span].min()),
        high=float(x[x <= c + span].max()),
        mean=float(x.mean()),
        n=len(x),
    )


def query(a):
    if a["view"] == "bulk_index":
        return dict(entries=list(INDEX.values()))
    key = key_of(a)
    meta = INDEX[key]
    if a["view"] == "bulk_genes":
        q = a.get("q", "").strip().upper()
        return dict(genes=[x for x in arrays(key)[0] if x.upper().startswith(q)][:40])
    genes, y = choose(a, key)
    n0 = meta["n_reference"]
    rows = [
        dict(unit=name, arm=arm, x=float(y[0, j]), y=float(y[1, j]) if len(y) == 2 else None)
        for j, (name, arm) in enumerate(zip(samples(meta), arms(meta)))
    ]
    ref = y[:, :n0]
    case = y[:, n0:]
    corr = {}
    if len(genes) == 2:
        corr["reference"] = _corr(*ref)
        corr["case"] = _corr(*case)
        if meta["paired"]:
            corr["change"] = _corr(*(case - ref))
        else:
            corr["combined"] = _corr(*y)
    box = {g: dict(reference=_box(ref[j]), case=_box(case[j])) for j, g in enumerate(genes)}
    return dict(meta=meta, rows=rows, genes=genes, effects=effect(key, genes), box=box, corr=corr)


def _table(meta, genes, y):
    yield ("gene\t" + "\t".join(samples(meta)) + "\narm\t" + "\t".join(arms(meta)) + "\n").encode()
    for i in range(0, len(genes), 256):
        b = io.StringIO()
        np.savetxt(b, y[i : i + 256], delimiter="\t", fmt="%.10g")
        yield "".join(
            g + "\t" + s + "\n"
            for g, s in zip(genes[i : i + 256], b.getvalue().splitlines(), strict=True)
        ).encode()


def _gzip(chunks):
    c = zlib.compressobj(2, zlib.DEFLATED, 31)
    for block in chunks:
        if data := c.compress(block):
            yield data
    yield c.flush()


def download(a):
    key = key_of(a)
    m = INDEX[key]
    tag = "HiMOHub_" + m["project"].split("/")[-1] + "_" + key
    if a["view"] == "bulk_matrix":
        genes, loc, y = arrays(key)
        return tag + "_matrix.tsv.gz", "application/gzip", _gzip(_table(m, genes, y))
    g, y = choose(a, key)

    def stream():
        yield ("unit\tarm\tgroup\t" + "\t".join(g) + "\n").encode()
        for j, (name, arm) in enumerate(zip(samples(m), arms(m))):
            yield (
                name
                + "\t"
                + arm
                + "\t"
                + m[arm]
                + "\t"
                + "\t".join("%.10g" % v for v in y[:, j])
                + "\n"
            ).encode()

    return tag + "_expression.tsv", "text/tab-separated-values; charset=utf-8", stream()
