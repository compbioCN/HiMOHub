"""Request-local spatial reads for multi325 only. No query or vector cache."""

from functools import wraps
import numpy as np


class _Reader:
    __slots__ = ("sp", "_path", "_arrays")

    def __init__(self, sp):
        self.sp = sp
        self._path = self._arrays = None

    def __getattr__(self, key):
        return getattr(self.sp, key)

    def val(self, p, n, j):
        # Sections are processed consecutively. Discard the previous read-only
        # triplet on the first sparse access for a different section.
        if self._path != p:
            self._arrays = None
            self._arrays = self.sp.sparse(p)
            self._path = p
        a, b, c = self._arrays
        sl = slice(c[j], c[j + 1])
        # Match spatial_service30.val, including its dtype and duplicate writes.
        x = np.zeros(n, "f")
        x[b[sl]] = a[sl]
        return x


def install(multi325):
    if getattr(multi325.related, "_speed331", False):
        return
    original = multi325.related

    @wraps(original)
    def related(sp, d):
        return original(_Reader(sp), d)

    related._speed331 = True
    multi325.related = related
