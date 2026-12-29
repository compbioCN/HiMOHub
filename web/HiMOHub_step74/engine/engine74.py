"""Bounded search and signed counts for sampled public comparisons.

Install after the baseline matrix services have registered their overlays. The
four computation paths pass the finished statistics, never expression arrays.
"""

from array import array
from collections import OrderedDict
from dataclasses import dataclass
from itertools import islice
from pathlib import Path
from secrets import token_hex
import logging
import mmap
import re
import threading
import time
import numpy as np

MAX_BYTES = 96 * 1024**2
MAX_ITEMS = 64
TTL = 1800
MAX_NAMES = 24 * 1024**2
MAX_QUERY = 110
MAX_PAGE = 100
_cache = OrderedDict()
_lock = threading.Lock()
_saved = []
_service = None
_visible = None
_log = logging.getLogger("HiMOHub")


def _signature(path):
    s = path.stat()
    return s.st_dev, s.st_ino, s.st_size, s.st_mtime_ns


def _line_starts(text, term, chunk=262144):
    """Scan mapped source IDs with bounded temporary storage and exact boundaries."""
    needle = b"\n" + term.encode().lower() + b"\n"
    for j in range(0, len(text), chunk):
        # One previous delimiter plus the tail of the last possible match. Each
        # source identifier starts in exactly one block, even on a boundary.
        block = text[max(0, j - 1) : j + chunk + len(needle) - 2].lower()
        if j == 0:
            block = b"\n" + block
        pos = block.find(needle)
        while pos >= 0:
            yield j + pos
            pos = block.find(needle, pos + len(needle) - 1)


class MatrixNames:
    """Large molecular matrices already have a newline index in the release."""

    size = 2048

    def __init__(self, key):
        # key is resolved against svc.INDEX when registering. No request path is used.
        folder = _service.MX / key
        self.names = folder / "names.txt"
        self.offsets = folder / "offset.npy"
        self.version = _signature(self.names), _signature(self.offsets)

    def find(self, term, row, render):
        if self.version != (_signature(self.names), _signature(self.offsets)):
            raise ValueError("Matrix changed")
        starts = np.load(self.offsets, mmap_mode="r", allow_pickle=False)
        with (
            self.names.open("rb") as stream,
            mmap.mmap(stream.fileno(), 0, access=mmap.ACCESS_READ) as text,
        ):

            def feature(i):
                return text[starts[i] : starts[i + 1] - 1].decode("utf-8")

            if row is not None:
                return render(iter([row]), feature, None)
            # Exact whole-line IDs. Match the source feature, not parts of coordinates.
            indices = (int(starts.searchsorted(pos)) for pos in _line_starts(text, term))
            return render(indices, feature, None)


class PackedNames:
    """Share symbol and source identifiers across comparisons of one matrix."""

    def __init__(self, n, feature, gene, level):
        raw, keys = bytearray(), bytearray()
        starts, offsets = array("I", [0]), array("I", [0])
        for i in range(n):
            f, g = str(feature(i)), str(gene(i) or "") if gene else ""
            if "\x00" in f or "\x00" in g or "\n" in f or "\n" in g:
                raise ValueError("Unsupported labels")
            raw.extend((f + "\x00" + g).encode())
            starts.append(len(raw))
            terms = [f, g]
            if level == "gene" and "|" in f:
                terms.extend(f.split("|"))
            if " · " in f:
                terms.extend(f.split(" · "))
            # Newlines are field delimiters. Empty labels cannot be requested.
            keys.extend(("\n" + "\n".join(x.casefold().strip() for x in terms if x)).encode())
            offsets.append(len(keys))
            if len(raw) + len(keys) + 8 * i > MAX_NAMES:
                raise ValueError("Name index budget")
        keys.append(10)
        self.raw, self.keys = raw, keys
        self.starts = np.frombuffer(starts, dtype=np.uint32)
        self.offsets = np.frombuffer(offsets, dtype=np.uint32)
        self.size = sum(x.__sizeof__() for x in (raw, keys, starts, offsets)) + 2048

    def _labels(self, i):
        return self.raw[self.starts[i] : self.starts[i + 1]].decode().split("\x00")

    def _ids(self, term):
        value = ("\n" + term.casefold() + "\n").encode()
        pos = 0
        while True:
            match = self.keys.find(value, pos)
            if match < 0:
                return
            i = int(self.offsets.searchsorted(np.uint32(match), side="right")) - 1
            yield i
            pos = int(self.offsets[i + 1])

    def find(self, term, row, render):
        ids = iter([row]) if row is not None else self._ids(term)
        return render(ids, lambda i: self._labels(i)[0], lambda i: self._labels(i)[1])


@dataclass
class _Results:
    matrix: tuple
    names: object
    stats: object
    reverse: bool
    bytes: int

    def read(self):
        if isinstance(self.stats, tuple):
            path, stamp, n = self.stats
            if _signature(path) != stamp:
                raise ValueError("Results changed")
            out = np.load(path, mmap_mode="r", allow_pickle=False)
            if out.shape != (n, 9) or out.dtype != np.float64:
                raise ValueError("Results changed")
            return out
        return self.stats


@dataclass
class _Entry:
    vectors: tuple
    results: object
    expires: float = 0

    def tally(self, cutoff):
        result = dict(total=sum(v.shape[1] for v in self.vectors), lookup=self.results is not None)
        for j, metric in enumerate(("p", "q")):
            up, down, equal = (int(v[j].searchsorted(cutoff, side="left")) for v in self.vectors)
            result.update({metric: up + down + equal, metric + "_up": up, metric + "_down": down})
        return result

    def size(self):
        extra = self.results.bytes if self.results else 0
        return 4096 + sum(v.nbytes for v in self.vectors) + extra


def _bytes():
    # Under _lock. Count a shared identifier index only once.
    books = {id(v.results.names): v.results.names.size for v in _cache.values() if v.results}
    return sum(v.size() for v in _cache.values()) + sum(books.values())


def _get(token):
    if not isinstance(token, str) or len(token) != 24:
        return None
    now = time.monotonic()
    with _lock:
        item = _cache.get(token)
        if item is not None:
            if item.expires <= now:
                _cache.pop(token)
                return None
            _cache.move_to_end(token)
            item.expires = now + TTL
        return item


def _retain(out, shown, key, d, feature, gene, level, reverse, available, source_n):
    if not key or feature is None or _service is None or not d:
        return None
    r = _service.INDEX.get(key)
    if not r or (_visible is not None and r["idx"] not in _visible):
        return None
    field = d.get("field")
    groups = r["fields"].get(field, {})
    if field == _service.MANUAL or d.get("a") not in groups or d.get("b") not in groups:
        return None
    # The array service can restrict displayed rows after whole-array correction.
    # Only the chosen rows may be looked up. Counts retain the original denominator.
    if d.get("rows"):
        out = out[shown]
        out = out[np.argsort(out[:, 0], kind="stable")]
    if not np.all(out[1:, 0] > out[:-1, 0]):
        raise ValueError("Unordered source identifiers")
    if isinstance(out, np.memmap) and out.mode == "r" and out.filename:
        path = Path(out.filename)
        stats, size = (path, _signature(path), len(out)), 2048
    elif out.nbytes + 2048 <= available:
        # Copy only the finished slice. Do not pin a larger allocation via its base.
        stats = np.array(out, dtype=np.float64, order="C", copy=True)
        size = stats.nbytes + 2048
    else:
        return None

    matrix = (key, level, bool(gene), source_n)
    with _lock:
        book = next(
            (
                v.results.names
                for v in reversed(_cache.values())
                if v.results and v.results.matrix == matrix
            ),
            None,
        )
    if book is None:
        if r["kind"] == "mx" and gene is None:
            book = MatrixNames(key)
        else:
            # A bounded cache entry covers the source matrix, not just tested rows.
            n = source_n if source_n is not None else int(out[-1, 0]) + 1
            if n > 500000:
                return None
            book = PackedNames(n, feature, gene, level)
    if size + book.size > available:
        return None
    return _Results(matrix, book, stats, reverse, size)


def register(
    out,
    shown,
    *,
    key=None,
    params=None,
    feature=None,
    gene=None,
    level="",
    reverse=False,
    source_n=None,
):
    if len(out) == len(shown):
        return None
    order = (4, 3) if reverse else (3, 4)
    a, b = (out[:, j] for j in order)

    def sorted_pq(mask):
        values = np.ascontiguousarray(out[mask, 7:9].T, dtype=np.float64)
        values.sort(axis=1)
        return values

    vectors = (sorted_pq(a > b), sorted_pq(a < b), sorted_pq(~((a > b) | (a < b))))
    item = _Entry(vectors, None)
    try:
        item.results = _retain(
            out,
            shown,
            key,
            params,
            feature,
            gene,
            level,
            reverse,
            MAX_BYTES - item.size(),
            source_n,
        )
    except (
        ValueError,
        OSError,
        IndexError,
        TypeError,
        KeyError,
        OverflowError,
        MemoryError,
    ) as exc:
        _log.warning("Comparison lookup unavailable (%s)", type(exc).__name__)
    answer = item.tally(0.05)
    if item.size() > MAX_BYTES:
        return answer
    token = token_hex(12)
    with _lock:
        item.expires = time.monotonic() + TTL
        _cache[token] = item
        while len(_cache) > MAX_ITEMS or _bytes() > MAX_BYTES:
            _cache.popitem(last=False)
    return dict(answer, token=token)


def query(d):
    cutoff = float(d["cutoff"])
    if not 0 < cutoff <= 1:
        raise ValueError("Choose a cutoff above 0 and at most 1.")
    item = _get(d.get("token"))
    return item.tally(cutoff) if item else dict(expired=True)


def _integer(value, low, high):
    if (
        isinstance(value, bool)
        or not isinstance(value, (int, str))
        or not re.fullmatch("[0-9]{1,10}", str(value))
    ):
        raise ValueError("Check the requested result range.")
    n = int(value)
    if not low <= n <= high:
        raise ValueError("Check the requested result range.")
    return n


def _matches(out, indices, offset, limit):
    # The numeric results are sorted by source row. Use the same P order as the TSV.
    ids = out[:, 0]
    best = np.empty(0, dtype=np.int64)
    total = 0
    for batch in iter(lambda: list(islice(indices, 4096)), []):
        targets = np.asarray(batch, dtype=np.float64)
        ix = ids.searchsorted(targets)
        valid = ix < len(out)
        ix = ix[valid]
        hits = ix[ids[ix] == targets[valid]]
        if not len(hits):
            continue
        total += len(hits)
        best = np.concatenate([best, hits])
        best = best[np.lexsort((best, out[best, 7]))[: offset + limit]]
    return total, best[offset : offset + limit]


def lookup(d):
    if set(d) - {"view", "token", "q", "offset", "limit"}:
        raise ValueError("Unknown lookup parameters.")
    q = d.get("q")
    if not isinstance(q, str) or len(q) > MAX_QUERY or not q.strip() or not q.isprintable():
        raise ValueError("Use one identifier of up to 110 characters.")
    q = q.strip()
    row = _integer(q[1:], 1, 2147483647) - 1 if q.startswith("#") else None
    offset = _integer(d.get("offset", 0), 0, 2147483647)
    limit = _integer(d.get("limit", 25), 1, MAX_PAGE)
    item = _get(d.get("token"))
    if not item:
        return dict(expired=True)
    info = item.results
    if info is None:
        return dict(unavailable=True)

    def render(indices, feature, gene):
        out = info.read()
        total, ix = _matches(out, indices, offset, limit)
        rows = list(_service.display_rows(out, ix, feature, gene))
        if info.reverse:
            for r in rows:
                r["na"], r["nb"] = r["nb"], r["na"]
                r["a"], r["b"] = r["b"], r["a"]
                r["effect"] = r["a"] - r["b"]
                r["lo"], r["hi"] = -r["hi"], -r["lo"]
        return dict(rows=rows, total=total, offset=offset, limit=limit)

    try:
        return info.names.find(q, row, render)
    except (OSError, ValueError, IndexError, TypeError, OverflowError, MemoryError) as exc:
        _log.warning("Comparison results unavailable (%s)", type(exc).__name__)
        return dict(unavailable=True)


def uninstall():
    global _service, _visible
    while _saved:
        obj, attr, old = _saved.pop()
        setattr(obj, attr, old)
    with _lock:
        _cache.clear()
    _service = _visible = None


def install(c):
    global _service, _visible
    cached = c.get("cached46") or __import__("cached46")
    svc = cached.svc
    threshold = svc.threshold63
    if _saved:
        if _service is svc:
            return
        raise RuntimeError("A different comparison service is already installed.")
    changes = [
        (threshold, "register", register),
        (threshold, "query", query),
    ]
    _service = svc
    _visible = c.get("visible")
    try:
        for obj, attr, fn in changes:
            _saved.append((obj, attr, getattr(obj, attr)))
            setattr(obj, attr, fn)
    except Exception:
        uninstall()
        raise
