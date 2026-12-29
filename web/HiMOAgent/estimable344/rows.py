"""Check selected S300 gene values against the actual expression service."""

from functools import lru_cache
from urllib.parse import urlencode
import warnings
import numpy as np
import array59
import cached46


def link(row, target):
    return "/assay?" + urlencode(
        dict(
            idx=row["idx"],
            key=row["key"],
            selected=row["key"],
            mode="expression",
            field=row["field"],
            gene=target,
        )
    )


def exact_range(values):
    vals = values[np.isfinite(values)]
    if not vals.size:
        return None
    return float(vals.min()), float(vals.max())


@lru_cache(maxsize=96)
def inspect(key, idx, field, case, ref, gene):
    """Return compact row summaries, without retaining column values or donor codes."""
    svc = cached46.svc
    design = svc.INDEX[key]
    first, second, meta = svc.design(design, dict(field=field, a=case, b=ref))
    if meta["paired"]:
        return
    _, _, m = svc.bulk.resolve(dict(idx=str(idx), key=key))
    x, ids, genes = svc.bulk.values(key, m)
    hits = [j for j, g in enumerate(genes) if g.upper() == gene]
    if not hits or len(hits) > 32:
        return
    arms = ([j for group in first for j in group], [j for group in second for j in group])
    cols = arms[0] + arms[1]
    if len(cols) != len(set(cols)):
        return
    raw = np.asarray(x[hits], dtype=float)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        med = np.nanmedian(raw, axis=0)
        values = [np.array([np.nanmean(med[ii]) for ii in groups]) for groups in (first, second)]
    if key in array59.ARRAYS:
        names = array59.genes(key)[0]
        match = [j for j, g in enumerate(names) if g.upper() == gene]
        if len(match) != 1:
            return
        y = array59.aggregate(key)[0][match[0]]
        if not np.array_equal(med, y, equal_nan=True):
            return
    elif len(hits) != 1:
        return
    selected = {ids[j].upper() for j in hits}
    ambiguous = set(g.upper() for g in genes if g and g.upper() in selected)
    counts = {s: 0 for s in selected}
    for name in ids:
        if name.upper() in counts:
            counts[name.upper()] += 1
    source = []
    for j, v in zip(hits, raw):
        name = ids[j]
        span = exact_range(v[cols])
        # The expression API resolves symbols before feature IDs.
        accessible = bool(name and name.upper() not in ambiguous and counts[name.upper()] == 1)
        source.append(
            dict(
                row=j + 1,
                feature=name,
                span=span,
                accessible=accessible,
                varies=(span[0] != span[1]) if span else None,
            )
        )
    extents = [exact_range(z) for z in values]
    return dict(
        source=source,
        source_rows=len(hits),
        variable_rows=sum(r["varies"] is True for r in source),
        n=[int(np.isfinite(med[ii]).sum()) for ii in arms],
        observed=[int(np.isfinite(z).sum()) for z in values],
        measurement_span=exact_range(med[cols]),
        unit_ranges=extents,
        collapsed=bool(meta["collapsed"]),
        constant=all(v and v[0] == v[1] for v in extents),
    )


def get(row):
    if row["kind"] not in ("bulk", "array") or row["status"] != "measured":
        return
    p = inspect(*(row[k] for k in ("key", "idx", "field", "case", "ref", "gene")))
    if not p or p["n"] != [row["n1"], row["n2"]] or p["collapsed"] != row["collapsed"]:
        return
    if row["effect_status"] == "tested":
        if p["observed"] != [row["test_n1"], row["test_n2"]] or p["constant"]:
            return
    elif row["effect_status"] == "untestable":
        if not p["constant"] and min(p["observed"]) >= 3:
            return
    else:
        return
    return p
