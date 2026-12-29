"""Study-restricted expression and assay comparisons on the displayed matrix scale."""

import json, re, threading, warnings
from collections import Counter, defaultdict
from pathlib import Path
import numpy as np
from scipy import special, stats
import service_bk31 as bulk
import threshold63

HERE = Path(__file__).resolve().parent
MX = HERE.parents[1] / "HiMOHub_step30/multi31/mat"
INDEX = json.loads((HERE / "groups.json").read_text())
PRIDE = json.loads((HERE / "pride_genes.json").read_text())
LOCK = threading.BoundedSemaphore(2)
MANUAL = "Custom columns"


def source(d):
    k = d.get("key", "")
    record = INDEX.get(k)
    if record is None or str(record["idx"]) != str(d.get("idx", "")):
        raise ValueError("Choose a listed matrix in this study.")
    return k, record


def columns(value, n, limit=None):
    """One-based comma-separated numbers or compact ranges, validated before expansion."""
    selected = set()
    if not re.fullmatch(r"\d+(?:-\d+)?(?:,\d+(?:-\d+)?)*", value):
        raise ValueError("Choose columns by number or range, separated by commas.")
    for chunk in value.split(","):
        i, j = map(int, (chunk.split("-")[0], chunk.split("-")[-1]))
        if i < 1 or j > n or j < i or limit and j - i + 1 > limit:
            raise ValueError("Check the selection against the matrix dimensions.")
        selected.update(range(i, j + 1))
        if limit and len(selected) > limit:
            raise ValueError("Choose up to 250 rows or clear the selection to test all rows.")
    return sorted(selected)


def design(r, d):
    field = d.get("field", "")
    a, b = d.get("a", ""), d.get("b", "")
    if field == MANUAL:
        x, y = columns(a, r["n"]), columns(b, r["n"])
        a, b = "Custom group 1", "Custom group 2"
    else:
        arms = r["fields"].get(field, {})
        if a == b or a not in arms or b not in arms:
            raise ValueError("Choose two different observed groups in one category.")
        x, y = arms[a], arms[b]
    if len(x) < 3 or len(y) < 3 or set(x) & set(y):
        raise ValueError("Choose at least three different columns per group, without overlap.")
    donor = r["donors"] or [None] * r["n"]

    def units(ids):
        grouped = defaultdict(list)
        for j in ids:
            grouped[donor[j - 1] or -j].append(j - 1)
        return grouped

    one, two = units(x), units(y)
    pairs = sorted(set(one) & set(two))
    if pairs:
        if len(pairs) < 3:
            raise ValueError(
                "These groups share donors but have fewer than three complete donor pairs."
            )
        ix = [one[h] for h in pairs]
        iy = [two[h] for h in pairs]
    else:
        ix, iy = list(one.values()), list(two.values())
        if min(len(ix), len(iy)) < 3:
            raise ValueError(
                "Each group needs at least three units after averaging repeated donor codes."
            )
    summary = dict(
        field=field,
        first=a,
        second=b,
        columns1=len(x),
        columns2=len(y),
        paired=bool(pairs),
        n1=len(ix),
        n2=len(iy),
        collapsed=any(len(v) > 1 for v in ix + iy),
        unmatched=len(one) + len(two) - 2 * len(pairs) if pairs else 0,
        missingDonor=sum(not donor[j - 1] for j in x + y),
    )
    return ix, iy, summary


def open_matrix(k, r):
    if r["kind"] == "mx":
        folder = MX / k
        info = json.loads((folder / "info.json").read_text())
        x = np.load(folder / "matrix.npy", mmap_mode="r")
        off = np.load(folder / "offset.npy", mmap_mode="r")
        names = np.memmap(folder / "names.txt", dtype=np.uint8, mode="r")

        def feature(j):
            return names[off[j] : off[j + 1] - 1].tobytes().decode("utf-8")

        gene = None
        if k == "1799_main":
            gene = lambda j: PRIDE.get(feature(j), "")
        elif k in {
            "1776_main",
            "1798_main",
            "1801_pg",
            "1801_ug",
            "1805_main",
            "1807_main",
            "1810_main",
            "1812_pg",
            "1812_ug",
            "1813_main",
            "1815_main",
            "1818_main",
            "1820_main",
        }:

            def gene(j):
                symbol = feature(j).split(" · ")[0]
                return symbol if re.fullmatch(r"[A-Z][A-Z0-9.-]{1,30}", symbol) else ""
        elif info["assay"] == "Targeted RNA" and "miRNA" not in info["title"]:
            gene = (
                lambda j: feature(j) if re.fullmatch(r"[A-Z][A-Z0-9.-]{1,30}", feature(j)) else ""
            )
        scale = info["scale"]
    else:
        _, resolved, meta = bulk.resolve(dict(idx=r["idx"], key=k))
        if resolved != k:
            raise ValueError("Unknown expression matrix.")
        x, labels, genes = bulk.values(k, meta)
        scale = meta["units"]
        feature = labels.__getitem__
        gene = genes.__getitem__ if meta["mapped_genes"] else None
    if x.shape[1] != r["n"]:
        raise ValueError("The matrix labels have changed. Reload the study.")
    return x, feature, gene, scale


def fold(z, units):
    if all(len(u) == 1 for u in units):
        return np.asarray(z[:, [u[0] for u in units]], dtype="float64")
    return np.column_stack([np.nanmean(z[:, u], axis=1, dtype="float64") for u in units])


def differential(x, one, two, paired, subset):
    m = len(subset) if subset is not None else len(x)
    # Keep just the final numeric statistics. Avoid materializing all donor columns for large arrays.
    out = np.empty((m, 9), "float64")
    pos = 0
    step = min(8192, max(128, 1200000 // x.shape[1]))
    with warnings.catch_warnings(), np.errstate(invalid="ignore", divide="ignore"):
        warnings.simplefilter("ignore", RuntimeWarning)
        for start in range(0, m, step):
            z = x[start : start + step] if subset is None else x[subset[start : start + step]]
            a, b = fold(z, one), fold(z, two)
            if paired:
                bad = ~(np.isfinite(a) & np.isfinite(b))
                a[bad] = b[bad] = np.nan
            na, nb = np.isfinite(a).sum(1), np.isfinite(b).sum(1)
            ma, mb = np.nanmean(a, axis=1), np.nanmean(b, axis=1)
            if paired:
                var = np.nanvar(a - b, axis=1, ddof=1) / na
                df = na - 1
            else:
                va = np.nanvar(a, axis=1, ddof=1) / na
                vb = np.nanvar(b, axis=1, ddof=1) / nb
                var = va + vb
                df = var**2 / (va**2 / (na - 1) + vb**2 / (nb - 1))
            use = np.flatnonzero(
                (na >= 3) & (nb >= 3) & (var > 0) & np.isfinite(var) & np.isfinite(df) & (df > 0)
            )
            if not len(use):
                continue
            row = start + use
            se = np.sqrt(var[use])
            delta = ma[use] - mb[use]
            p = 2 * special.stdtr(df[use], -np.abs(delta / se))
            dst = out[pos : pos + len(use)]
            dst[:, :8] = np.column_stack(
                (
                    row if subset is None else subset[row],
                    na[use],
                    nb[use],
                    ma[use],
                    mb[use],
                    se,
                    df[use],
                    p,
                )
            )
            pos += len(use)
    if not pos:
        raise ValueError(
            "No testable features. Each needs at least three finite values per group or three complete pairs and a nonzero standard error."
        )
    out = out[:pos]
    order = np.argsort(out[:, 7], kind="stable")
    out[order, 8] = np.minimum.accumulate((out[order, 7] * pos / np.arange(1, pos + 1))[::-1])[
        ::-1
    ].clip(max=1)
    return out, order


def display_rows(out, ix, feature, gene):
    for start in range(0, len(ix), 4096):
        data = out[ix[start : start + 4096]]
        ci = special.stdtrit(data[:, 6], 0.975) * data[:, 5]
        for (row, n1, n2, a, b, _, __, p, q), w in zip(data.tolist(), ci.tolist()):
            j = int(row)
            effect = a - b
            yield dict(
                row=j + 1,
                feature=feature(j),
                gene=(gene(j) or "") if gene else "",
                na=int(n1),
                nb=int(n2),
                a=a,
                b=b,
                effect=effect,
                lo=effect - w,
                hi=effect + w,
                p=p,
                q=q,
            )


def enrich(out, gene, library):
    if not gene:
        return None, 0
    mapped = [gene(int(j)) for j in out[:, 0]]
    counts = Counter(mapped)
    rows = [
        (symbol, float(r[3] - r[4]), float(r[7]), float(r[8]))
        for symbol, r in zip(mapped, out)
        if symbol and counts[symbol] == 1
    ]
    if len(rows) < 5:
        return None, len(rows)
    from compare44 import ora

    return ora(rows, library=library), len(rows)


def correlation(d, x, one, two, feature):
    i, j = int(d.get("x", 0)) - 1, int(d.get("y", 0)) - 1
    if i == j or min(i, j) < 0 or max(i, j) >= len(x):
        raise ValueError("Choose two distinct features from the matrix.")

    def pair(arm):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            values = fold(x[[i, j]], arm)
        a, b = values[:, np.isfinite(values).all(0)]
        obj = dict(n=len(a), points=np.column_stack((a, b)).tolist())
        if len(a) >= 3 and np.ptp(a) > 0 and np.ptp(b) > 0:
            r, p = stats.pearsonr(a, b)
            rho, p2 = stats.spearmanr(a, b)
            obj.update(r=float(r), p=float(p), rho=float(rho), spearmanP=float(p2))
        return obj

    return dict(x=feature(i), y=feature(j), one=pair(one), two=pair(two))


def execute(d, download=False):
    k, r = source(d)
    view = d.get("view", "groups")
    if view == "groups" and not download:
        incompatible = []
        units = {}
        if r["donors"]:
            from itertools import combinations

            for field, arms in r["fields"].items():
                units[field] = {
                    k: len({r["donors"][i - 1] or -i for i in indices})
                    for k, indices in arms.items()
                }
                for a, b in combinations(arms, 2):
                    try:
                        design(r, dict(field=field, a=a, b=b))
                    except ValueError as exc:
                        incompatible.append([field, a, b, str(exc)])
        return dict(
            fields=r["fields"], source=r["source"], n=r["n"], incompatible=incompatible, units=units
        )
    if view not in ("compare", "enrich", "correlation") or download and view != "compare":
        raise ValueError("Unknown matrix operation.")
    one, two, summary = design(r, d)
    x, feature, gene, scale = open_matrix(k, r)
    if view == "correlation":
        return correlation(d, x, one, two, feature)
    subset = np.array(columns(d["rows"], len(x), 250)) - 1 if d.get("rows") else None
    out, order = differential(x, one, two, summary["paired"], subset)
    if download:

        def records():
            for row in display_rows(out, order, feature, gene):
                yield [
                    summary["field"],
                    summary["first"],
                    summary["second"],
                    scale,
                    "Paired t" if summary["paired"] else "Welch t",
                    *row.values(),
                ]

        header = [
            "compare_by",
            "group1",
            "group2",
            "scale",
            "test",
            "row",
            "feature",
            "gene",
            "n1",
            "n2",
            "mean1",
            "mean2",
            "difference",
            "ci_low",
            "ci_high",
            "p",
            "bh_q",
        ]
        return (
            "HiMOHub_" + k + "_comparison.tsv",
            "text/tab-separated-values; charset=utf-8",
            bulk.export(header, records()),
        )
    ora, mapped = enrich(out, gene, d.get("library", "bp"))
    if view == "enrich":
        return ora
    total = len(out)
    ix = order
    if total > 25000:
        # Preserve the highest ranked rows, plus a systematic sample across the full P range.
        ix = np.r_[order[:3000], order[np.linspace(3000, total - 1, 5000, dtype=int)]]
    rows = list(display_rows(out, ix, feature, gene))
    return dict(
        summary=summary,
        unit=scale,
        total=total,
        requested=len(subset) if subset is not None else len(x),
        tally=threshold63.register(
            out, ix, key=k, params=d, feature=feature, gene=gene, source_n=len(x)
        ),
        hits=int((out[:, 8] < 0.05).sum()),
        rows=rows,
        ora=ora,
        mapped=mapped,
    )


def query(d):
    with LOCK:
        return execute(d)


def download(d):
    with LOCK:
        return execute(d, True)
