"""Leave-one-gene-out sensitivity for public matrix score–feature correlations.

The original builder works on matrix columns, before tissue selection or
averaging repeated samples. Reconstruct and verify only the requested score.
"""

from collections import defaultdict
from types import SimpleNamespace
import warnings
import numpy as np
import tissue274, pair275, viability281


def _member(svc, d, z):
    axis = d.get("gene", "").strip().upper()
    y = d.get("gene2", "").strip().upper()
    key = d.get("key")
    if (
        d.get("view") != "trace"
        or not axis.startswith("SET.")
        or not axis[4:].isdigit()
        or len(axis) > 9
        or not y
        or y.startswith("SET.")
        or not z.get("by_arm")
        or len(z.get("labels", [])) != 2
        or d.get("field", "") != z.get("field274")
        or key not in svc.INDEX
        or svc.INDEX[key]["kind"] != "bk"
        or str(svc.INDEX[key]["idx"]) != str(d.get("idx"))
    ):
        return
    bulk = svc.bulk
    spec = bulk.tissue274.get(key, {}).get(d.get("field"))
    if not spec and d.get("by275") != "1":
        return
    reg, k, m = bulk.resolve(d)
    i = int(axis[4:])
    if k != key or i >= len(m["scores"]):
        return
    rec = m["scores"][i]
    if rec["name"] != z["labels"][0] or z["counts"][0] != len(rec["genes"]):
        return
    # service_bk31.trace prioritizes mapped gene symbols over feature IDs.
    # A single-probe Y is left intact, but all probes for its gene leave X.
    target = z["labels"][1].split(" · ", 1)[0]
    if target not in rec["genes"]:
        return
    if y != target.upper():
        _, ids, genes = bulk.matrix(k)
        if any(g.upper() == y for g in genes):
            return
        mapped = {g for g, p in zip(genes, ids) if p.upper() == y}
        if mapped != {target}:
            return
    return target, rec, i, reg, k, m, spec


def matches(svc, d, z):
    """Canonical scored gene for a displayed Y, or None when not applicable."""
    matched = _member(svc, d, z)
    return matched[0] if matched else None


def _scores(x, genes, panel, rec, overlay):
    # S30 takes the probe median in the input dtype. The S59/S65/S237
    # reannotations first store medians in float64. Both standardize in f4.
    pos = defaultdict(list)
    need = set(panel)
    for j, g in enumerate(genes):
        if g in need:
            pos[g].append(j)

    def vector(ix):
        if len(ix) == 1:
            return x[ix[0]]
        a = x[ix]
        return np.nanmedian(a.astype("f8", copy=False) if overlay else a, axis=0)

    names = sorted(pos)
    if not names:
        raise ValueError("No mapped members.")
    a = np.vstack([vector(pos[g]) for g in names]).astype("f4")
    sd = np.nanstd(a, axis=1, ddof=1)
    ix = {g: j for j, g in enumerate(names) if np.isfinite(sd[j]) and sd[j] > 1e-7}
    if [g for g in panel if g in ix] != rec["genes"]:
        raise ValueError("Scored membership mismatch.")
    a = (a - np.nanmean(a, axis=1)[:, None]) / np.maximum(1e-7, sd[:, None])
    return a[[ix[g] for g in rec["genes"]]]


def _mean(v):
    score = np.nanmean(v, axis=0)
    score[np.isfinite(v).sum(0) < 0.5 * len(v)] = np.nan
    return score


def adjust(svc, d, z):
    """Produce a fresh trace on shared finite columns or an explicit reason."""
    meta = {}

    def unavailable(message):
        return dict(reason288=message, loo288=meta)

    try:
        matched = _member(svc, d, z)
        if not matched:
            return unavailable("The second profile does not identify one scored member.")
        gene, rec, i, reg, k, m, spec = matched
        bulk = svc.bulk
        term = rec["term"]
        lib, name, panel = bulk.defs()[term]
        before = len(rec["genes"])
        total = len(panel)
        if (
            not 0 <= term < 135
            or (lib, name, total) != (rec["library"], rec["name"], rec["total"])
            or rec["genes"].count(gene) != 1
            or panel.count(gene) != 1
        ):
            return unavailable("The original signature definition could not be verified.")
        after = before - 1
        minimum = max(3, (total - 1 + 4) // 5)
        meta.update(
            gene=gene,
            term=term,
            program=name,
            library=lib,
            before=before,
            after=after,
            total_before=total,
            total_after=total - 1,
            minimum=minimum,
            minimum_per_column=(after + 1) // 2,
            columns=len(m["samples"]),
        )
        if after < minimum:
            return unavailable(
                f"Only {after} genes remain. The reduced signature requires at least {minimum}."
            )
        path = bulk.score_path(k)
        saved = np.load(path, mmap_mode="r", allow_pickle=False)[i]
        x, ids, genes = bulk.values(k, m)
        y = d["gene2"].strip().upper()
        h = [j for j, g in enumerate(genes) if g.upper() == y] or [
            j for j, p in enumerate(ids) if p.upper() == y
        ]
        if len(h) != z["counts"][1] or {genes[j] for j in h} != {gene}:
            return unavailable("The second profile does not map to a unique scored gene.")
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            v = _scores(x, genes, panel, rec, path != bulk.D / (k + ".score.npy"))
            if not np.array_equal(_mean(v), saved, equal_nan=True):
                return unavailable("The original matrix score could not be reproduced exactly.")
            score = _mean(v[[g != gene for g in rec["genes"]]])
            second = np.nanmedian(np.asarray(x[h], dtype="f8"), axis=0)
        prev = np.isfinite(saved)
        now = np.isfinite(score)
        meta.update(
            finite_before=int(prev.sum()),
            finite_after=int(now.sum()),
            columns_lost=int((prev & ~now).sum()),
            columns_gained=int((now & ~prev).sum()),
        )
        if meta["finite_after"] < 2:
            return unavailable(
                "Fewer than 2 matrix columns meet the reduced score coverage requirement."
            )
        raw = dict(
            labels=[f"{name} (without {gene})", z["labels"][1]],
            counts=[after, len(h)],
            series=[list(map(bulk.tag, s)) for s in (score, second)],
        )
        if spec:
            # Per-request adapter only. Never replace shared service functions.
            source = SimpleNamespace(resolve=lambda _: (reg, k, m), trace=lambda *_: raw)
            adjusted = tissue274.trace(svc, source, d, spec)
        else:
            adjusted = pair275.calculate(svc, k, m, d, raw)
        adjusted["loo288"] = meta
        return viability281.annotate(adjusted)
    except (IndexError, KeyError, ValueError, OSError, TypeError, FloatingPointError):
        return unavailable(
            "The reference score, gene mapping or sample grouping could not be verified."
        )
