"""Study co-detection on public reference atlas profiles, sharing the pair plot request."""

from collections import OrderedDict
from functools import wraps
from threading import Lock
from urllib.parse import urlencode
import re
import numpy as np

_LEVELS = ("lineage", "subtype", "local")
_FIELDS = {"id", "level", "x", "y"}
_LIMIT = 48
_PLOTS = 4
_cache = OrderedDict()
_lock = Lock()
_stripes = [Lock() for _ in range(16)]
_b = None
_original = None


def _selection(q):
    if (
        not isinstance(q, dict)
        or set(q) != _FIELDS
        or any(type(v) is not str for v in q.values())
        or not re.fullmatch(r"0|[1-9][0-9]{0,2}", q["id"])
        or int(q["id"]) >= 260
        or q["level"] not in _LEVELS
    ):
        raise ValueError("Choose a study and annotation level.")
    ids = []
    for axis in ("x", "y"):
        gene = q[axis]
        if not 1 <= len(gene) <= 64 or not gene.isascii() or gene.upper() not in _b.sc._GENEMAP:
            raise ValueError("Select two exact atlas gene symbols.")
        ids.append(_b.sc._GENEMAP[gene.upper()])
    if ids[0] == ids[1]:
        raise ValueError("Choose two distinct genes.")
    return int(q["id"]), q["level"], ids


def _correlation(ab):
    # Match browse30.pair, including its n and variance requirements.
    if len(ab) < 5:
        return None
    x, y = ab.T
    if np.ptp(x) > 0 and np.ptp(y) > 0:
        return round(float(np.corrcoef(x, y)[0, 1]), 5)
    return None


def _histogram(ab):
    bounds = [[0, max(0.01, float(axis.max(initial=0)))] for axis in ab.T]
    h, x, y = np.histogram2d(*ab.T, bins=45, range=bounds)
    return h.astype(np.int32), x, y


def _table(i, k, genes, labels, codes, state):
    # For each axis 0 is missing, 1 measured zero and 2 measured positive.
    encoded = codes.astype(np.int64)
    encoded *= 9
    encoded += state
    counts = np.bincount(encoded, minlength=9 * len(labels)).reshape(len(labels), 3, 3)
    reference = _b.data[np.ix_(genes, _b.ixs[i, k])]
    margins = np.stack([counts.sum(axis=2), counts.sum(axis=1)])
    if (
        not np.array_equal(counts.sum(axis=(1, 2)), [t["n"] for t in labels])
        or not np.array_equal(margins[:, :, 1:].sum(axis=2), reference[:, :, 1])
        or not np.array_equal(margins[:, :, 2], reference[:, :, 2])
    ):
        raise ValueError("Gene coverage does not match the study annotations.")
    return counts


def _compute(i, genes, plot, entry):
    """Load only two public sparse gene columns. No profile arrays enter the cache."""
    a = _b.sc.values(i, list(genes))
    info = _b.sc.info(i)
    if a.shape != (info["n"], 2) or (a < 0).any() or np.isinf(a).any():
        raise ValueError("Invalid expression summary.")
    path = _b.sc.path(i) / "layout.npz"
    if entry is not None:
        # A new population histogram needs values, but no new summaries or tests.
        k, j = plot
        mask = np.isfinite(a).all(axis=1)
        if j:
            with np.load(path, allow_pickle=False) as f:
                mask &= f[k] == j - 1
        hist = _histogram(a[mask])
        bins = entry["bins"].copy()
        bins[plot] = hist
        while len(bins) > _PLOTS:
            bins.popitem(last=False)
        return dict(entry, bins=bins)
    # The orientation is canonical in the cache. Requested order is restored on output.
    flags = np.isfinite(a).astype(np.uint8)
    flags += a > 0
    state = flags[:, 0] * 3 + flags[:, 1]
    ok = (flags[:, 0] > 0) & (flags[:, 1] > 0)
    del flags
    shared = a[ok]
    del a
    full_r = _correlation(shared)
    tables = {}
    correlations = {}
    bins = OrderedDict()
    if plot is None or plot[1] == 0:
        bins["all", 0] = _histogram(shared)
    with np.load(path, allow_pickle=False) as f:
        for k in _LEVELS:
            labels = info["fields"][k]
            codes = f[k]
            counts = _table(i, k, genes, labels, codes, state)
            total = counts.sum(axis=0)
            if "all" in tables and not np.array_equal(tables["all"], total):
                raise ValueError("Joint coverage differs by annotation level.")
            tables["all"] = total
            tables[k] = counts
            # Stable grouping keeps the original row order for Pearson while avoiding
            # a full cell-vector scan for every population.
            sizes = tables[k][:, 1:, 1:].sum(axis=(1, 2))
            order = np.argsort(codes[ok], kind="stable")
            grouped = np.split(shared[order], np.cumsum(sizes)[:-1])
            correlations[k] = [full_r] + [_correlation(group) for group in grouped]
            if plot is not None and plot[0] == k and plot[1]:
                bins[plot] = _histogram(grouped[plot[1] - 1])
            del grouped, order
    return dict(tables=tables, r=correlations, bins=bins)


def _get(i, genes, plot):
    key = (i, genes)
    with _stripes[hash(key) % len(_stripes)]:
        with _lock:
            entry = _cache.get(key)
            if entry is not None and (plot is None or plot in entry["bins"]):
                _cache.move_to_end(key)
                return entry
        entry = _compute(i, genes, plot, entry)
        with _lock:
            _cache[key] = entry
            _cache.move_to_end(key)
            while len(_cache) > _LIMIT:
                _cache.popitem(last=False)
        return entry


def _stats(table):
    x = int(table[1:, :].sum())
    y = int(table[:, 1:].sum())
    n = int(table[1:, 1:].sum())
    return dict(
        profiles=int(table.sum()),
        x_measured=x,
        y_measured=y,
        x_positive=int(table[2, :].sum()) if x else None,
        y_positive=int(table[:, 2].sum()) if y else None,
        shared=n,
        both=int(table[2, 2]) if n else None,
        x_only=int(table[2, 1]) if n else None,
        y_only=int(table[1, 2]) if n else None,
        neither=int(table[1, 1]) if n else None,
        pct=100 * int(table[2, 2]) / n if n else None,
    )


def _render(i, k, ids, index=None):
    info = _b.sc.info(i)
    labels = info["fields"][k]
    if index is not None and not 0 <= index <= len(labels):
        raise ValueError("Unknown cell type.")
    plot = None if index is None else (k, index) if index else ("all", 0)
    reverse = ids[0] > ids[1]
    entry = _get(i, tuple(sorted(ids)), plot)
    tables = entry["tables"]

    def stats(m):
        return _stats(m.T if reverse else m)

    correlations = entry["r"][k]
    rows = [
        dict(label=t["label"], index=j, color=t["color"], r=correlations[j + 1], **stats(m))
        for j, (t, m) in enumerate(zip(labels, tables[k], strict=True))
    ]
    x, y = (_b.sc._GENES[j] for j in ids)
    url = "/study?" + urlencode(dict(id=i, tab="pair", group=k, gene=x + "," + y, index=index or 0))
    summary = dict(
        id=i,
        project=info["project"],
        level=k,
        x=x,
        y=y,
        url=url,
        rows=rows,
        r=correlations[0],
        **stats(tables["all"]),
    )
    if plot is None:
        return summary
    legacy = [
        dict(
            population=t.get("label", "All profiles"),
            measured=t["shared"],
            both=t["both"] or 0,
            r=t["r"],
        )
        for t in [summary] + rows
    ]
    h, bx, by = entry["bins"][plot]
    if int(h.sum()) != legacy[index]["measured"]:
        raise ValueError("The selected histogram does not match its shared measurements.")
    if reverse:
        h, bx, by = h.T, by, bx
    return dict(rows=legacy, h=h.tolist(), x=bx.tolist(), y=by.tolist(), co78=summary)


def resolve(query):
    """Return only joint statistics for a named public study and two genes."""
    return _render(*_selection(query))


def install(c):
    """Call after the validated response and context overlays."""
    global _b, _original
    b = c["b"]
    if _b is b:
        return
    if _b is not None:
        raise RuntimeError("Another atlas is already bound.")
    c["engine76"].install(c)
    original = b.pair

    @wraps(original)
    def pair(d):
        # Preserve other legacy uses of pair(), including the older query planner.
        k = d.get("level", "lineage")
        if k not in _LEVELS or set(d) - {"id", "level", "index", "gene"}:
            return original(d)
        names = re.split(r"[,\s]+", d.get("gene", "").strip())
        if len(names) != 2:
            raise ValueError("Choose two distinct genes.")
        selected = _selection(dict(id=str(d["id"]), level=k, x=names[0], y=names[1]))
        return _render(*selected, index=int(d.get("index", 0)))

    _b, _original = b, original
    b.pair = pair


def uninstall():
    global _b, _original
    if _b is not None:
        _b.pair = _original
    _b = _original = None
    with _lock:
        _cache.clear()
