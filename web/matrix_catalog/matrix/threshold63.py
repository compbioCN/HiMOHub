"""Exact display-only counts for a sampled plot. Never recompute a test or change the FDR family."""

from collections import OrderedDict
from threading import Lock
from secrets import token_hex
import numpy as np

# Only retain the two sorted significance vectors, independent of any sample or gene IDs.
_cache = OrderedDict()
_lock = Lock()
_max_bytes = 96 * 1024**2


def _counts(values, cutoff):
    return dict(
        total=values.shape[1],
        p=int(values[0].searchsorted(cutoff, side="left")),
        q=int(values[1].searchsorted(cutoff, side="left")),
    )


def register(out, shown, **context):
    """Count selected results. Only the searchable engine retains context."""
    if len(out) == len(shown):
        return None
    values = np.array(out[:, 7:9].T, dtype=np.float64, order="C", copy=True)
    values.sort(axis=1)
    token = token_hex(12)
    with _lock:
        _cache[token] = values
        while sum(arr.nbytes for arr in _cache.values()) > _max_bytes or len(_cache) > 64:
            _cache.popitem(last=False)
    return dict(_counts(values, 0.05), token=token)


def query(d):
    cutoff = float(d["cutoff"])
    if not 0 < cutoff <= 1:
        raise ValueError("Choose a cutoff above 0 and at most 1.")
    token = d["token"]
    with _lock:
        if token not in _cache:
            return dict(expired=True)
        _cache.move_to_end(token)
        values = _cache[token]
    return _counts(values, cutoff)
