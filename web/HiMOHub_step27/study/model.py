"""Matched descriptive statistics on de-identified study strata. No respondent export."""

from pathlib import Path
import json, numpy as np, itertools
from scipy.stats import t, false_discovery_control
from perstudy import service as s
from functools import lru_cache

D = Path(__file__).resolve().parent / "index"


@lru_cache(maxsize=260)
def header(i):
    if i not in range(len(s._STUDIES)):
        raise ValueError("Unknown project.")
    return json.loads((D / str(i) / "info.json").read_text())


@lru_cache(18)
def raw(i):
    with np.load(D / str(i) / "programs.npz", allow_pickle=False) as f:
        return {k: f[k] for k in f.files}


def key(i, level):
    vals = s.info(i)["fields"][level]
    return [z["label"] for z in vals]


def view(i, level):
    h = header(i)
    a = raw(i)
    sub = a["sub"]
    lin = np.array(h["parents"])[sub]
    unit = a["unit"]
    code = a["group"] * (h["donors"] + 1) + unit + 1
    b, irow = np.unique(code, return_inverse=True)
    pop = lin if level == "lineage" else sub
    width = len(key(i, level))
    ix = irow * width + pop
    return a, ix, (len(b), width), b // (h["donors"] + 1), b % (h["donors"] + 1) - 1


def mat(weights, ix, shape):
    return np.bincount(ix, weights=weights, minlength=np.prod(shape)).reshape(shape)


def compare(x, y, mask):
    k = mask.sum(axis=0)
    j = k.clip(min=1)
    x = np.where(mask, x, 0)
    y = np.where(mask, y, 0)
    u = x.sum(0) / j
    v = y.sum(0) / j
    se = np.sqrt(np.sum(((x - y) - (u - v)) ** 2 * mask, axis=0) / ((j - 1).clip(min=1) * j))
    ok = (k >= 5) & (se > 1e-10)
    change = u - v
    stat = change[ok] / se[ok]
    p = 2 * t.sf(abs(stat), k[ok] - 1)
    span = t.ppf(0.975, k[ok] - 1) * se[ok]
    return [
        dict(
            slot=int(n),
            pairs=int(k[n]),
            a=float(u[n]),
            b=float(v[n]),
            delta=float(change[n]),
            lo=float(change[n] - r),
            hi=float(change[n] + r),
            p=float(prob),
        )
        for n, r, prob in zip(np.flatnonzero(ok), span, p)
    ]


def pair_results(i):
    h = header(i)
    a = raw(i)
    lookup = {
        g["group"]: set(a["unit"][(a["group"] == g["group"]) & (a["unit"] >= 0)].tolist())
        for g in h["groups"]
        if g["donors"] >= 5
    }
    models = []
    lin_names = key(i, "lineage")
    for u, v in itertools.combinations(lookup, 2):
        n = len(lookup[u] & lookup[v])
        if n < 5 or h["groups"][u]["modality"] != h["groups"][v]["modality"]:
            continue
        rows = []
        for level in ["lineage", "subtype"]:
            a, ix, shape, group, unit = view(i, level)
            ids, j, k = np.intersect1d(unit[group == u], unit[group == v], return_indices=True)
            left = np.flatnonzero(group == u)[j[ids >= 0]]
            right = np.flatnonzero(group == v)[k[ids >= 0]]
            assert len(left) == n and (unit[left] == unit[right]).all()
            counts = mat(a["count"], ix, shape)
            if level == "lineage":
                totals = counts
                den = np.broadcast_to(counts.sum(1, keepdims=True), counts.shape)
            else:
                den = totals[:, h["parents"]]
            values = counts * 100 / np.maximum(den, 1)
            names = key(i, level)
            for z in compare(values[left], values[right], (den[left] >= 30) & (den[right] >= 30)):
                j = z.pop("slot")
                rows.append(
                    dict(
                        level=level,
                        population=names[j],
                        measure="Fraction (pp)",
                        parent="All" if level == "lineage" else lin_names[h["parents"][j]],
                        **z,
                    )
                )
            if level == "lineage":
                good = (counts[left] >= 20) & (counts[right] >= 20)
                for pname, sums in zip(a["labels"], a["sums"]):
                    mu = mat(sums, ix, shape) / counts.clip(min=1)
                    for z in compare(mu[left], mu[right], good):
                        j = z.pop("slot")
                        rows.append(
                            dict(
                                level="program",
                                population=names[j],
                                measure=str(pname),
                                parent=names[j],
                                **z,
                            )
                        )
        if rows:
            for r, q in zip(rows, false_discovery_control([r["p"] for r in rows])):
                r["q"] = q
            models.append(dict(a=u, b=v, donors=n, rows=sorted(rows, key=lambda x: x["p"])))
    return models


def custom(i, level, genes):
    # Sparse lookup restricted to profiles with all selected genes measured.
    a, ix, shape, group, unit = view(i, level)
    with np.load(D / str(i) / "index.npz") as v:
        g = v["group"]
        uk = v["unit"]
        c = v[level]
    code = g * (header(i)["donors"] + 1) + uk + 1
    loc = np.searchsorted(group * (header(i)["donors"] + 1) + unit + 1, code) * shape[1] + c
    count = np.zeros(np.prod(shape))
    total = count.copy()
    for u, j, n in s._UNITS[i]:
        if not s._COVER[u, genes].all():
            continue
        base = s.path(i) / str(u)
        ptr, rr, val = [
            np.load(base / (k + ".npy"), mmap_mode="r") for k in ("ptr", "row", "value")
        ]
        m = loc[j : j + n]
        count += np.bincount(m, minlength=len(count))
        for a in genes:
            seg = slice(ptr[a], ptr[a + 1])
            total += np.bincount(m[rr[seg]], weights=val[seg], minlength=len(total))
    return count.reshape(shape), total.reshape(shape) / len(genes)


def fetch(i, level, name="", gene="", min_n=20):
    if level not in ("lineage", "subtype") or min_n not in [5, 10, 20, 30, 50, 100]:
        raise ValueError("Unknown grouping or minimum size")
    a, ix, shape, g, unit = view(i, level)
    h = header(i)
    n = mat(a["count"], ix, shape)
    if gene:
        genes = s.parse({"gene": gene})
        if not genes:
            raise ValueError("Enter one or more gene symbols.")
        n, v = custom(i, level, genes)
        title = ", ".join(s._GENES[k] for k in genes)
    elif name:
        if name not in s.programs(i):
            raise ValueError("Program not available for this project.")
        title = name
        v = mat(a["sums"][a["labels"].tolist().index(name)], ix, shape)
    else:
        title = "Cell fraction (%)"
        v = n * 100
        if level == "lineage":
            n = np.broadcast_to(n.sum(1, keepdims=True), shape)
        else:
            a2, ix2, shape2, g2, u2 = view(i, "lineage")
            assert np.array_equal(g, g2) and np.array_equal(unit, u2)
            n = mat(a2["count"], ix2, shape2)[:, h["parents"]]
    names = key(i, level)
    lin = key(i, "lineage")
    rows = []
    for q in h["groups"]:
        m = g == q["group"]
        d = m & (unit >= 0)
        num = v[m].sum(0)
        den = n[m].sum(0)
        div = v[d] / np.maximum(n[d], 1)
        keep = n[d] >= min_n
        for j, lab in enumerate(names):
            if den[j] <= 0:
                continue
            vals = div[keep[:, j], j]
            med = {}
            if len(vals) >= 3:
                a1, md, c1 = np.quantile(vals, [0.25, 0.5, 0.75])
                med = dict(median=md, p25=a1, p75=c1)
            rows.append(
                dict(
                    stratum=q["group"],
                    population=lab,
                    parent=lin[h["parents"][j]] if level == "subtype" else "All",
                    denominator=int(den[j]),
                    pooled=float(num[j] / den[j]),
                    eligible=len(vals),
                    **med,
                )
            )
    return dict(rows=rows, title=title, min_n=min_n)


def paired_expression(i, level, u, v, gene="", program=""):
    if level not in ("lineage", "subtype"):
        raise ValueError("Select a population level.")
    if gene and program:
        raise ValueError("Specify one gene set or one program.")
    genes = s.parse({"gene": gene}) if gene else s.programs(i).get(program, [])
    if not len(genes):
        raise ValueError("No measured gene set selected.")
    label = ", ".join(s._GENES[a] for a in genes) if gene else program
    n, z = custom(i, level, genes)
    _, _, _, g, k = view(i, level)
    codes, j, l = np.intersect1d(k[g == u], k[g == v], return_indices=True)
    a = np.flatnonzero(g == u)[j[codes >= 0]]
    b = np.flatnonzero(g == v)[l[codes >= 0]]
    assert (k[a] == k[b]).all()
    x = z / n.clip(min=1)
    pops = key(i, level)
    parents = key(i, "lineage")
    rows = []
    for r in compare(x[a], x[b], (n[a] >= 20) & (n[b] >= 20)):
        t = r.pop("slot")
        rows.append(
            dict(
                level=level,
                measure=label,
                population=pops[t],
                parent=pops[t] if level == "lineage" else parents[header(i)["parents"][t]],
                **r,
            )
        )
    if rows:
        for r, q in zip(rows, false_discovery_control([r["p"] for r in rows])):
            r["q"] = q
    return dict(
        a=u,
        b=v,
        donors=len(a),
        rows=sorted(rows, key=lambda r: r["p"]),
        genes=[s._GENES[w] for w in genes],
    )
