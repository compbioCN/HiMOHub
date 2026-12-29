"""Evidence for a single completed within-group matrix correlation.

Wrappers collect only the labels and design metadata already resolved for this
request. No matrix is reopened and neither coordinates nor donor IDs are saved.
"""

from collections import OrderedDict
from contextvars import ContextVar
from functools import lru_cache, wraps
from itertools import chain, permutations
from secrets import token_hex
from urllib.parse import urlencode
import json
import math
import re
import threading
import time
import numpy as np


TTL = 1800
LIMIT = 128
MAX_BYTES = 2 * 1024**2
MAX_RECORD = 32768
_ALLOWED = {"idx", "key", "view", "field", "a", "b", "level", "rows", "x", "y"}
_service = None
_generation = None
_current = ContextVar("correlation75", default=None)
_saved = []
_items = OrderedDict()
_lock = threading.Lock()
_BAD = (AttributeError, KeyError, TypeError, IndexError, ValueError, OverflowError)


class _Observed(dict):
    """The private receipt is not a response field and cannot come from JSON."""


def _row(v):
    if type(v) not in (str, int) or not re.fullmatch(r"[1-9][0-9]{0,8}", str(v)):
        raise ValueError("Select a source row.")
    return int(v)


def _number(v, low, high):
    if type(v) in (int, float) and math.isfinite(v) and low <= v <= high:
        return float(v)
    return None


def _ranks(g):
    """Twice the centered midranks. Only small groups need this input."""
    n = g["n"]
    if not 3 <= n <= 8 or len(g["points"]) != n:
        return None

    def rank(v):
        ordered = sorted(v)
        return tuple(2 * ordered.index(x) + ordered.count(x) - n for x in v)

    x, y = zip(*g["points"])
    return rank(x), rank(y)


@lru_cache(maxsize=6)
def _indices(n):
    """Cache only labeled permutation indices, never feature values or ranks."""
    if not 3 <= n <= 8:
        raise ValueError("Exact rank test requires 3 to 8 complete observations.")
    indices = np.fromiter(
        chain.from_iterable(permutations(range(n))), dtype=np.uint8, count=n * math.factorial(n)
    ).reshape(-1, n)
    indices.flags.writeable = False
    return indices


def _spearman(group):
    """Apply the matrix endpoint's P-value rule to a separate group record."""
    out = dict(group, spearmanP=None, spearmanMethod="unavailable")
    n = group["n"]
    if n < 3 or _number(group.get("rho"), -1, 1) is None:
        return out
    if n > 8:
        p = _number(group.get("spearmanP"), 0, 1)
        if p is not None:
            out.update(spearmanP=p, spearmanMethod="approximate")
        return out
    ranks = _ranks(group)
    if not ranks or not all(any(v) for v in ranks):
        return out
    # The denominator of rho is invariant under permutation, even with ties.
    # Dot products fit in int16 (absolute bound 8*7*7). No rounding at the tail.
    x, y = np.asarray(ranks, dtype=np.int16)
    scores = y[_indices(n)] @ x
    tail = np.count_nonzero(np.abs(scores) >= abs(y @ x))
    out.update(spearmanP=tail / len(scores), spearmanMethod="exact")
    return out


def _stats(group, size):
    n = group["n"]
    points = group["points"]
    if type(n) is not int or not 0 <= n <= size or len(points) != n:
        raise ValueError("Invalid correlation denominator.")
    out = dict(n=n, r=None, p=None, rho=None, spearmanP=None)
    if n == 0:
        return dict(out, status="missing")
    if n < 3:
        return dict(out, status="insufficient")
    r = _number(group.get("r"), -1, 1)
    p = _number(group.get("p"), 0, 1)
    rho = _number(group.get("rho"), -1, 1)
    sp = _number(group.get("spearmanP"), 0, 1)
    if None in (r, p, rho, sp):
        # Inspect coordinates only for a missing coefficient and discard them here.
        if any(all(pair[j] == points[0][j] for pair in points) for j in (0, 1)):
            return dict(out, status="constant")
        out["status"] = "unavailable"
    else:
        out["status"] = "ok"
    if r is not None and p is not None:
        out.update(r=r, p=p)
    if rho is not None and sp is not None:
        out.update(rho=rho, spearmanP=sp)
    return out


def _labels(k, result):
    ctx = _current.get()
    if ctx is None or ctx["key"] != k:
        return
    try:
        matrix, source, symbol, scale = result
        n = len(matrix)
        if ctx["rows"]:
            chosen = _service.columns(ctx["rows"], n, 250)
            if not all(ctx[t + "_row"] in chosen for t in ("x", "y")):
                return
        for axis in ("x", "y"):
            j = ctx[axis + "_row"] - 1
            if j >= n:
                return
            raw = str(source(j))
            name = str(symbol(j) or "") if symbol else ""
            label = name if ctx["level"] == "gene" else raw
            if not label or not raw:
                return
            ctx[axis + "_expected"] = label
            if ctx["native"] and " · " in raw:
                name, raw = raw.rsplit(" · ", 1)
            ctx[axis] = name or raw
            ctx[axis + "_source"] = raw
            ctx[axis + "_gene"] = "" if ctx["native"] else name
        ctx["scale"] = str(scale)
    except _BAD:
        ctx["invalid"] = True


def _start(d, by_idx, arrays, native, replay):
    if set(d) - _ALLOWED or d.get("field") == _service.MANUAL:
        return None
    k, r = _service.source(d)
    rec = by_idx[r["idx"]]
    if not rec.get("project") or not rec.get("assay"):
        return None
    x, y = _row(d["x"]), _row(d["y"])
    if x == y:
        return None
    args = {key: d[key] for key in ("idx", "key", "a", "b", "field")}
    if k in arrays.ARRAYS:
        level = arrays.level(d, k)
        args["level"] = level
    else:
        if d.get("level"):
            return None
        level = "taxon" if rec["assay"] == "16S" else "feature"
    if d.get("rows"):
        args["rows"] = d["rows"]
    # replay72 validates that both labels are distinct arms of the selected field.
    url = replay.url(args) + "&" + urlencode({"cx75": x, "cy75": y})
    if len(url) > 5100:
        return None
    return dict(
        key=k,
        idx=r["idx"],
        level=level,
        project=rec["project"],
        assay=rec["assay"],
        group_field=d["field"],
        group1=d["a"],
        group2=d["b"],
        x_row=x,
        y_row=y,
        rows=args.get("rows", ""),
        native=k in native,
        url=url,
    )


def _finish(ctx, z, cached, arrays, groups):
    if ctx.get("invalid") or any(ctx[t + "_expected"] != z[t] for t in ("x", "y")):
        return None
    k = ctx["key"]
    design = ctx["design"]
    if (ctx["group_field"], ctx["group1"], ctx["group2"]) != (
        design["field"],
        design["first"],
        design["second"],
    ):
        return None
    unit = "measurements" if design["missingDonor"] else "donors"
    if k in arrays.ARRAYS:
        unit = arrays.unit(k, design)
    elif k in groups.CLR:
        # The group comparison can use an adjusted model. Correlation uses the CLR rows.
        unit = "samples" if k == groups.RA else "pairs" if design["paired"] else "participants"
        ctx["scale"] = "log₂ CLR"
    elif k in getattr(cached, "more47", {}):
        units = {"1803_main": "specimens", "1787_scce5faab1": "samples"}
        unit = units.get(k, "libraries" if k.startswith(("2160_", "1837_", "1838_")) else unit)
    keep = (
        "idx",
        "project",
        "assay",
        "group_field",
        "group1",
        "group2",
        "level",
        "url",
        "scale",
        "x",
        "y",
        "x_gene",
        "y_gene",
        "x_source",
        "y_source",
        "x_row",
        "y_row",
    )
    result = {name: ctx[name] for name in keep}
    result.update(
        unit=unit,
        method="Within-group Pearson and Spearman correlations",
        paired=bool(design["paired"]),
        n1=design["n1"],
        n2=design["n2"],
        one=_stats(z["one"], design["n1"]),
        two=_stats(z["two"], design["n2"]),
    )
    if not all(v.isprintable() or not v for v in result.values() if isinstance(v, str)):
        return None
    return result


def _signature(d):
    # Only normalized, validated matrix selections enter a receipt.
    return tuple(sorted((k, str(v)) for k, v in d.items()))


def _fingerprint(z):
    return (
        z["x"],
        z["y"],
        tuple(
            (tuple(g.get(k) for k in ("n", "r", "p", "rho", "spearmanP")), _ranks(g))
            for g in (z["one"], z["two"])
        ),
    )


def _verified(d, response):
    if not isinstance(response, _Observed) or not getattr(response, "receipt", None):
        return None
    try:
        generation, issued, signature, stats, summary = response.receipt
        if (
            not _saved
            or generation is not _generation
            or issued + 60 < time.monotonic()
            or signature != _signature(d)
            or stats != _fingerprint(response)
        ):
            return None
        return summary
    except _BAD:
        return None


def capture(d, response):
    """Use the same endpoint statistics for the scatterplot and verified evidence."""
    if d.get("view") != "correlation" or not isinstance(response, dict):
        return response
    verified = _verified(d, response)
    out = dict(response, view75=None)
    for side in ("one", "two"):
        if isinstance(response.get(side), dict):
            out[side] = _spearman(response[side])
    if verified is None:
        return out
    try:
        summary = dict(verified)
        for side in ("one", "two"):
            g = out[side]
            summary[side] = dict(
                verified[side], spearmanP=g["spearmanP"], spearmanMethod=g["spearmanMethod"]
            )
        payload = json.dumps(
            summary, ensure_ascii=False, separators=(",", ":"), allow_nan=False
        ).encode()
        if len(payload) > MAX_RECORD:
            return out
        token = token_hex(16)
        with _lock:
            _items[token] = (time.monotonic() + TTL, payload)
            while len(_items) > LIMIT or sum(len(v[1]) + 256 for v in _items.values()) > MAX_BYTES:
                _items.popitem(last=False)
        out["view75"] = dict(token=token, source="correlation")
    except _BAD:
        pass
    return out


def resolve(view75):
    """Return a fresh, sanitized record. Invalid or expired views have no fallback."""
    if (
        not isinstance(view75, dict)
        or set(view75) != {"source", "token"}
        or view75.get("source") != "correlation"
    ):
        return None
    token = view75["token"]
    if not isinstance(token, str) or not re.fullmatch("[0-9a-f]{32}", token):
        return None
    with _lock:
        found = _items.get(token)
        if not found:
            return None
        until, payload = found
        if until <= time.monotonic():
            _items.pop(token)
            return None
        _items.move_to_end(token)
    return json.loads(payload)


def uninstall():
    global _service, _generation
    while _saved:
        obj, name, prior = _saved.pop()
        setattr(obj, name, prior)
    with _lock:
        _items.clear()
    _service = _generation = None


def install(c):
    """Use the service's current overlays. Call once after engine74.install."""
    global _service, _generation
    cached = c.get("cached46") or __import__("cached46")
    if _saved:
        if _service is cached.svc:
            return
        raise RuntimeError("A different correlation service is already installed.")
    svc = cached.svc
    arrays = c.get("array59") or __import__("array59")
    groups = c.get("groups47") or __import__("groups47")
    replay = c.get("replay72") or __import__("replay72")
    native = getattr(c.get("arrays65"), "NATIVE", {})
    by_idx = {r["idx"]: r for r in c["public_cat"]["rows"]}
    query, design, opened, aggregate = cached.query, svc.design, svc.open_matrix, arrays.aggregate
    generation = object()

    @wraps(design)
    def design75(r, d):
        out = design(r, d)
        ctx = _current.get()
        if ctx is not None:
            fields = ("field", "first", "second", "n1", "n2", "paired", "missingDonor")
            ctx["design"] = {k: out[2][k] for k in fields}
        return out

    @wraps(opened)
    def open75(k, r):
        result = opened(k, r)
        _labels(k, result)
        return result

    @wraps(aggregate)
    def aggregate75(k):
        result = aggregate(k)
        _labels(k, result)
        return result

    @wraps(query)
    def query75(d):
        if d.get("view") != "correlation":
            return query(d)
        try:
            ctx = _start(d, by_idx, arrays, native, replay)
        except _BAD:
            ctx = None
        current = _current.set(ctx)
        try:
            z = query(d)
        finally:
            _current.reset(current)
        if ctx is not None:
            try:
                meta = _finish(ctx, z, cached, arrays, groups)
                if meta is not None:
                    result = _Observed(z)
                    result.receipt = (
                        generation,
                        time.monotonic(),
                        _signature(d),
                        _fingerprint(z),
                        meta,
                    )
                    return result
            except _BAD:
                pass
        return z

    _service, _generation = svc, generation
    try:
        for obj, name, fn in (
            (cached, "query", query75),
            (svc, "design", design75),
            (svc, "open_matrix", open75),
            (arrays, "aggregate", aggregate75),
        ):
            _saved.append((obj, name, getattr(obj, name)))
            setattr(obj, name, fn)
    except Exception:
        uninstall()
        raise
