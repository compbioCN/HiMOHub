"""On-demand clinical group totals for the public, reference atlas named UMAP populations.

Call counts(i, k, j, by) after registration of service42 and the single-cell overlays.
Only aggregate counts are cached. No codes or individual records leave this module.
"""

from copy import deepcopy
from functools import lru_cache
import numpy as np

LEVELS = ("local", "lineage", "subtype")
ROLES = ("clinical", "site", "demographic")
BLOCK = 65536


def counts(i, k, j, by):
    """Return ordered rows; totals and shared_* exclude profiles without a group label."""
    if type(i) is not int or not 0 <= i < 260 or k not in LEVELS or type(by) is not str:
        raise ValueError("Select a public study, annotation and clinical field.")
    if j is not None and (type(j) is not int or j < 0):
        raise ValueError("Select a population in this study.")
    return deepcopy(_aggregate(i, k, j, by))


def _vector(src, key, n, limit):
    vec = src[key]
    if vec.shape != (n,) or vec.dtype.kind not in "iu" or vec.min() < 0 or vec.max() > limit:
        raise ValueError("Clinical and atlas vectors do not match.")
    return vec


def _add(out, group, ids, number, key):
    # A boolean incidence table, never a profile-by-subject matrix.
    m = len(out["rows"])
    seen = np.zeros((number + 1, m + 1), dtype=bool)
    linked = np.zeros(m + 1, dtype=np.int64)
    for off in range(0, len(group), BLOCK):
        g = group[off : off + BLOCK]
        v = ids[off : off + BLOCK]
        seen[v, g] = True
        linked += np.bincount(g[v > 0], minlength=m + 1)
    # Both code zeroes are missing metadata and are not part of the distinct counts.
    hit = seen[1:, 1:]
    per = hit.sum(axis=0)
    groups_per_id = hit.sum(axis=1)
    total = int(np.count_nonzero(groups_per_id))
    out[key + "s"] = total or None
    out["shared_" + key + "s"] = int(np.count_nonzero(groups_per_id > 1)) if total else None
    for idx, row in enumerate(out["rows"]):
        row[key + "s"] = int(per[idx]) or None
        row[key + "_profiles"] = int(linked[idx + 1])


@lru_cache(maxsize=128)
def _aggregate(i, k, j, by):
    import service42 as svc

    info = svc.sc.info(i)
    fields = svc.registry[i]["fields"]
    desc = fields.get(by)
    if not desc or desc["role"] not in ROLES or not 2 <= len(desc["labels"]) <= 30:
        raise ValueError("Select a public clinical grouping with 2 to 30 categories.")
    n = info["n"]
    labels = desc["labels"]
    mask = None
    if j is not None:
        family = info["fields"][k]
        if j >= len(family):
            raise ValueError("Unknown population.")
        with np.load(svc.sc.path(i) / "layout.npz", allow_pickle=False) as layout:
            mask = _vector(layout, k, n, len(family) - 1) == j
        if int(mask.sum()) != family[j]["n"]:
            raise ValueError("Population order changed.")
    with np.load(svc.OUT / f"{i}.npz", allow_pickle=False) as src:
        group = _vector(src, by, n, len(labels))
        if mask is not None:
            group = group[mask]
        bins = np.bincount(group, minlength=len(labels) + 1)
        rows = [
            dict(
                label=t,
                n=int(bins[h + 1]),
                donors=None,
                samples=None,
                donor_profiles=None,
                sample_profiles=None,
            )
            for h, t in enumerate(labels)
        ]
        out = dict(
            rows=rows,
            omitted=int(bins[0]),
            donors=None,
            samples=None,
            shared_donors=None,
            shared_samples=None,
        )
        for key in ("donor", "sample"):
            if key not in fields:
                continue
            number = len(fields[key]["labels"])
            ids = _vector(src, key, n, number)
            if mask is not None:
                ids = ids[mask]
            _add(out, group, ids, number, key)
            del ids
    return out
