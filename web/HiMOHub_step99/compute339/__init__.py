"""Use the existing S256 exact tail dispatch for complete public matrix comparisons."""

from contextvars import ContextVar
from functools import wraps

_KEYS = frozenset(("view", "idx", "key", "field", "a", "b", "level", "library"))


def eligible(service, d):
    """Gate this optimization, leaving all service-side validation in place."""
    if (
        not isinstance(d, dict)
        or d.keys() - _KEYS
        or d.get("view") not in ("compare", "enrich")
        or d.get("level", "gene") != "gene"
        or d.get("field") in (None, "", service.MANUAL)
        or not all(isinstance(v, str) for v in d.values())
    ):
        return False
    record = service.INDEX.get(d.get("key"))
    if not record or record.get("kind") != "bk" or str(record["idx"]) != d.get("idx"):
        return False
    groups = record["fields"].get(d["field"], {})
    a, b = d.get("a"), d.get("b")
    return bool(a and b and a != b and a in groups and b in groups)


def install(cached, compare):
    """Install once after matrix routing. No alteration to the request or returned data."""
    if getattr(cached, "_compute339", False):
        return
    if not callable(getattr(compare, "_donor_sf256", None)):
        raise RuntimeError("S256 exact enrichment helper is required.")
    original_query = cached.query
    original_ora = compare.ora
    active = ContextVar("matrix_ora339", default=False)

    @wraps(original_ora)
    def ora(rows, library="bp", *, _donor256=False):
        return original_ora(rows, library, _donor256=_donor256 or active.get())

    @wraps(original_query)
    def query(d):
        # Store a boolean only. A nested or concurrent query has its own scope.
        flag = active.set(eligible(cached.svc, d))
        try:
            return original_query(d)
        finally:
            active.reset(flag)

    compare.ora = ora
    cached.query = query
    cached._compute339 = True
