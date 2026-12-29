"""Sparse cell annotation, atlas projection, signature activity and case-reference similarity."""

from collections import Counter, defaultdict
from functools import lru_cache
from pathlib import Path
import json

import numpy as np
import scipy.sparse as sp

REF = Path(__file__).resolve().parent / "ref51"
MIN_SHARED = 150
MIN_MARKERS = 20
MIN_SIM = 0.20
CLASS_GAP = 0.03
SUBTYPE_GAP = 0.02
MIN_PROGRAMS = 30
BLOCK = 512


@lru_cache(maxsize=1)
def _reference():
    ref = json.loads((REF / "reference51.json").read_text())
    with np.load(REF / "centers51.npz", allow_pickle=False) as file:
        arrays = {k: file[k] for k in ("means", "local", "cluster", "xy")}
    if arrays["means"].shape != (258, 1378) or len(ref["programs"]) != 85:
        raise RuntimeError("The frozen mapping reference is incomplete.")
    return ref, arrays


def _norm(rows):
    lengths = np.linalg.norm(rows, axis=1, keepdims=True)
    return np.divide(rows, lengths, out=np.zeros_like(rows), where=lengths > 0)


def _transform(rows, weight):
    # Center across shared genes within each cell or reference, de-emphasizing
    # highly expressed markers in both vectors using the same reference weights.
    return _norm((rows - rows.mean(axis=1, keepdims=True)) * weight)


def _prepare(genes, ref):
    unique = {}
    for i, key in enumerate(genes):
        gene = str(key).strip().upper()
        if gene:
            unique[gene] = -1 if gene in unique else i
    ids = {k: v for k, v in unique.items() if v >= 0}
    lookup = np.asarray([ids.get(g.upper(), -1) for g in ref["genes"]])
    rows, cols, val, programs = [], [], [], []
    for i, p in enumerate(ref["programs"]):
        ix = [ids[g.upper()] for g in p["genes"] if g.upper() in ids]
        n, total = len(ix), len(p["genes"])
        valid = len(ids) >= 100 and n * 5 >= total * 4
        if valid:
            rows.extend(ix)
            cols.extend([i] * n)
            val.extend([1.0 / n] * n)
        programs.append(
            dict(
                name=p["name"], theme=p["theme"], matched=n, total=total, available=valid, mean=None
            )
        )
    mat = sp.csr_matrix((val, (rows, cols)), shape=(len(genes), len(programs)), dtype=np.float64)
    return ids, lookup, programs, mat


def _empty(cell_id, detected, markers):
    return dict(
        id=str(cell_id),
        type=None,
        subtype=None,
        cluster=None,
        similarity=None,
        gap=None,
        subtypeGap=None,
        status="Insufficient markers",
        x=None,
        y=None,
        detected=int(detected),
        markers=int(markers),
        disease=None,
        diseaseScore=None,
    )


def _project(z, cl, refids, weight, centers):
    """Use nearest project medians inside the winning cluster, with no noise."""
    out = np.empty((len(z), 2), dtype=np.float64)
    for k in np.unique(cl):
        pos = np.flatnonzero(cl == k)
        loc = np.flatnonzero(centers["cluster"] == k)
        local = centers["local"][np.ix_(loc, refids)]
        sim = z[pos] @ _transform(local, weight).T
        top = np.argsort(-sim, axis=1, kind="stable")[:, :5]
        a = np.take_along_axis(sim, top, axis=1)
        w = np.exp((a - a[:, :1]) / 0.03)
        w /= w.sum(axis=1, keepdims=True)
        out[pos] = np.einsum("ik,ikd->id", w, centers["xy"][loc[top]])
    return out


def _map(marker_values, rows, atlas, shared, weight, centers, normalized, classes, labels):
    z = _transform(marker_values, weight)
    sim = np.clip(z @ normalized.T, -1.0, 1.0)
    best = sim.argmax(axis=1)
    peak = sim[np.arange(len(best)), best]
    eligible = (peak >= MIN_SIM) & (np.count_nonzero(marker_values, axis=1) >= MIN_MARKERS)
    idx = np.flatnonzero(eligible)
    pos = _project(z[idx], best[idx], shared, weight, centers)
    other_type = classes[best, None] != classes[None, :]
    other_name = labels[best, None] != labels[None, :]
    gap = peak - np.where(other_type, sim, -np.inf).max(axis=1)
    fine = peak - np.where(~other_type & other_name, sim, -np.inf).max(axis=1)
    for j, row in enumerate(rows):
        if row["markers"] >= MIN_MARKERS and not eligible[j]:
            row["status"] = "Low similarity"
    for j, (x, y) in zip(idx, pos):
        row = rows[j]
        a = atlas[best[j]]
        status = (
            "Ambiguous class"
            if gap[j] < CLASS_GAP
            else "Ambiguous subtype"
            if fine[j] < SUBTYPE_GAP
            else "Matched"
        )
        row.update(
            type=a["type"],
            subtype=a["subtype"],
            cluster=a["cluster"],
            status=status,
            similarity=round(float(peak[j]), 6),
            gap=round(float(gap[j]), 6),
            subtypeGap=round(float(fine[j]), 6) if np.isfinite(fine[j]) else None,
            x=round(float(x), 5),
            y=round(float(y), 5),
        )


def _compare(scores, cells, disease_rows, available):
    """Compare square roots of mean program activities over identical dimensions."""
    by_type, patients = defaultdict(list), defaultdict(list)
    for i, cell in enumerate(cells):
        if cell["status"] in ("Matched", "Ambiguous subtype"):
            by_type[cell["type"]].append(i)
    for row in disease_rows:
        patients[row["type"]].append(row)
    result = []
    for t, ids in by_type.items():
        refs = patients[t]
        if len(refs) < 2:
            continue
        values = np.array([q["values"] for q in refs], dtype=float)
        mask = available & np.isfinite(values).all(axis=0)
        n = int(mask.sum())
        if n < MIN_PROGRAMS:
            continue
        v = values[:, mask]
        if np.any(v.sum(axis=1) == 0):
            continue
        reference = _norm(np.sqrt(v))
        q = scores[np.ix_(ids, mask)]
        if not np.any(q > 0):
            continue
        # The class result uses a query-class pseudomean, including detected
        # zeros. A single cell with all-zero program expression has no direction.
        avg = _norm(np.sqrt(q.mean(axis=0, keepdims=True)))
        total = np.clip(avg @ reference.T, 0, 1)[0]
        for j in np.argsort(-total, kind="stable"):
            row = {k: v for k, v in refs[j].items() if k != "values"}
            result.append(row | dict(n=len(ids), similarity=round(float(total[j]), 6), programs=n))
        sims = np.clip(_norm(np.sqrt(q)) @ reference.T, 0, 1)
        for i, sc in zip(ids, sims):
            j = int(sc.argmax())
            if sc[j] > 0 and np.count_nonzero(sc == sc[j]) == 1:
                cells[i].update(disease=refs[j]["disease"], diseaseScore=round(float(sc[j]), 6))
    return result


def analyze(X, genes, ids, scale="counts"):
    """Return a JSON-safe report. The input matrix is never altered.

    Supply cells by measured genes. Input scale is raw integer counts or
    natural log1p of counts per 10,000. Empty rows keep their original IDs.
    """
    if scale not in ("counts", "lognorm"):
        raise ValueError("Specify counts or lognorm as the matrix scale.")
    if not sp.issparse(X) or X.shape != (len(ids), len(genes)) or min(X.shape) < 1:
        raise ValueError(
            "Provide a nonempty sparse matrix with one ID per cell and one symbol per gene."
        )
    if len(set(map(str, ids))) != len(ids):
        raise ValueError("Cell IDs must be unique.")
    X = sp.csr_matrix(X, copy=False)
    if X.dtype.kind not in "iuf":
        raise ValueError("Expression must be numeric.")
    ref, centers = _reference()
    atlas = ref["atlas"]
    symbols, lookup, programs, membership = _prepare(genes, ref)
    shared = np.flatnonzero(lookup >= 0)
    available = np.array([p["available"] for p in programs])
    classes = np.unique([r["type"] for r in atlas], return_inverse=True)[1]
    labels = np.unique([r["subtype"] for r in atlas], return_inverse=True)[1]
    if len(shared) >= MIN_SHARED:
        means = centers["means"][:, shared].astype("f8")
        weight = (means.mean(axis=0) + 0.03) ** (-0.25)
        normalized = _transform(means, weight)
    scores = np.full((len(ids), 85), np.nan)
    cells = []
    for start in range(0, len(ids), BLOCK):
        stop = min(len(ids), start + BLOCK)
        a = X[start:stop].astype("f8", copy=False)
        if not np.isfinite(a.data).all() or np.any(a.data < 0):
            raise ValueError("Expression must contain finite, nonnegative measurements.")
        if scale == "counts" and np.any(a.data != np.floor(a.data)):
            raise ValueError("Counts must be integers. Use lognorm for log-normalized expression.")
        a.sum_duplicates()
        a.eliminate_zeros()
        size = np.asarray(a.sum(axis=1)).ravel()
        if not np.isfinite(size).all():
            raise ValueError("Non-finite library size.")
        detected = np.diff(a.indptr)
        if scale == "counts":
            factor = 10000.0 / np.maximum(size, 1.0)
            np.log1p(a.data * np.repeat(factor, detected), out=a.data)
        v = (a @ membership).toarray()
        # Uniform rows (including empty cells) carry no expression contrast.
        uniform = detected == 0
        for j in np.flatnonzero(detected == a.shape[1]):
            uniform[j] = np.ptp(a.data[a.indptr[j] : a.indptr[j + 1]]) == 0
        v[uniform] = np.nan
        v[:, ~available] = np.nan
        scores[start:stop] = v
        markers = a[:, lookup[shared]]
        rows = [
            _empty(cell, n, m)
            for cell, n, m in zip(ids[start:stop], detected, np.diff(markers.indptr), strict=True)
        ]
        if len(shared) >= MIN_SHARED:
            _map(
                markers.toarray(), rows, atlas, shared, weight, centers, normalized, classes, labels
            )
        cells.extend(rows)
    diseases = _compare(scores, cells, ref["diseases"], available)
    for p, col in zip(programs, scores.T):
        use = np.isfinite(col)
        p["scored"] = int(use.sum())
        if use.any():
            p["mean"] = round(float(col[use].mean()), 7)
    colors = {a["type"]: a["color"] for a in atlas}
    counts = Counter(q["type"] for q in cells if q["type"])
    types = [dict(type=k, n=n, color=colors[k]) for k, n in counts.most_common()]
    out = np.round(scores, 7).astype(object)
    out[~np.isfinite(scores)] = None
    meta = dict(
        cells=len(ids),
        genes=len(genes),
        uniqueGenes=len(symbols),
        shared=len(shared),
        mapped=sum(counts.values()),
        confident=sum(c["status"] == "Matched" for c in cells),
        classResolved=sum(c["status"] in ("Matched", "Ambiguous subtype") for c in cells),
        scale=scale,
        programs=sum(bool(p["scored"]) for p in programs),
        status=dict(Counter(v["status"] for v in cells)),
        reference=ref["meta"],
    )
    return dict(
        meta=meta,
        cells=cells,
        scores=out.tolist(),
        programs=programs,
        types=types,
        diseases=diseases,
        atlas=atlas,
    )
