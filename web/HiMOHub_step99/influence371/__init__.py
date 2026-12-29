"""Paired donor influence for public S367 summaries. No fits or significance calls."""

import csv
from functools import lru_cache
import gzip
from hashlib import sha256
import io
import json
import math
from pathlib import Path
from struct import Struct
import zlib

if __package__ and "." in __package__:
    from .. import lineages367 as previous
else:
    import lineages367 as previous

D = Path(__file__).resolve().parent
KEY = "GSE266616_TI_inflamed_vs_adjacent_S371"
SCOPE = "paired_influence_371"
UNIT = previous.UNIT
TERMS = (
    "total",
    "composition",
    "within",
    "one_sided",
    "sparse",
    "sensitive_composition",
    "sensitive_within",
)
PIDS = tuple(f"P{i + 1:02d}" for i in range(11))
TOL = 1e-12
_SYMBOLS = {
    "audit371.json": "c2be4a2435e9ca24bf5d3a1293b1b509913958eee7406f81c081fbfac4a91f2a",
    "index371.json.gz": "196ae410366d704dcc16b9eb8706e72575cc7edbbc4c81b1fe5c4f499faca071",
}
_RECORD = Struct("<2d")


def _raw(file):
    data = (D / file).read_bytes()
    if sha256(data).hexdigest() != _SYMBOLS[file]:
        raise ValueError("Paired influence release changed.")
    return data


def summary():
    return json.loads(_raw("audit371.json"))


@lru_cache(maxsize=1)
def _index():
    idx = json.loads(gzip.decompress(_raw("index371.json.gz")))
    info = summary()
    if (
        idx["summary"] != info
        or info["model"] != KEY
        or info["parent_model"] != previous.KEY
        or info["tolerance"] != TOL
        or idx["terms"] != list(TERMS)
        or info["source"] != previous.summary()["source"]
        or idx["genes"] != previous._index()[0]["genes"]
        or idx["order"]
        != [r["lineage"] for r in previous.composition() if r["status"] == "observed"]
        or idx["size"] != (D / "data371.bin").stat().st_size
    ):
        raise ValueError("Mismatched paired influence input.")
    by_name = {k.upper(): j for j, k in enumerate(idx["genes"])}
    records = list(csv.DictReader(io.StringIO(previous.donors_tsv().decode()), delimiter="\t"))
    counts = {
        (r["pair"], r["lineage"]): (
            int(r["profiles_1"]),
            int(r["profiles_2"]),
            int(r["total_1"]),
            int(r["total_2"]),
            r["support"],
        )
        for r in records
    }
    if len(by_name) != 15771 or len(counts) != 363:
        raise ValueError("Inconsistent study release.")
    return idx, by_name, counts


@lru_cache(maxsize=12)
def _block(i):
    idx = _index()[0]
    a, n, digest = idx["blocks"][i]
    with (D / "data371.bin").open("rb") as fh:
        fh.seek(a)
        b = fh.read(n)
    if sha256(b).hexdigest() != digest:
        raise ValueError("Unexpected donor data block.")
    data = zlib.decompress(b)
    size = min(idx["blocksize"], len(idx["genes"]) - i * idx["blocksize"])
    if len(data) != size * 11 * 19 * _RECORD.size:
        raise ValueError("Invalid donor data block size.")
    return data


def _sign(x):
    return 1 if x > TOL else -1 if x < -TOL else 0


def _range(x, ok, detected):
    """Use all 11 or all remaining 10 as the additive denominator."""
    n = sum(ok)
    n_detect = sum(detected)
    full = math.fsum(x) / 11
    loo = [math.fsum(x[:i] + x[i + 1 :]) / 10 for i in range(11)]
    left = [n - v for v in ok]
    kept = [n_detect - v for v in detected]

    def labels(pred):
        return [k for i, k in enumerate(PIDS) if pred(i)]

    low, high = min(loo), max(loo)
    lower = labels(lambda i: abs(loo[i] - low) <= TOL)
    upper = labels(lambda i: abs(loo[i] - high) <= TOL)
    lost = labels(lambda i: n and not left[i])
    lost_d = labels(lambda i: n_detect and not kept[i])
    pos = sum(v > TOL for v in loo)
    neg = sum(v < -TOL for v in loo)
    flips = labels(lambda i: _sign(full) * _sign(loo[i]) == -1)
    status = (
        "unsupported"
        if not n
        else "support_lost"
        if lost
        else "undetected"
        if not n_detect
        else "detection_lost"
        if lost_d
        else "reversal"
        if flips
        else "positive"
        if pos == 11 and full > TOL
        else "negative"
        if neg == 11 and full < -TOL
        else "zero"
        if pos + neg == 0
        else "reaches_zero"
    )
    supported = [a for a, b in zip(loo, left) if b]
    result = dict(
        estimate=full,
        low=low,
        high=high,
        low_pairs=lower,
        high_pairs=upper,
        supported_low=min(supported, default=None),
        supported_high=max(supported, default=None),
        support=n,
        detected=n_detect,
        nonzero=sum(abs(v) > TOL for v in x),
        remaining_min=min(left),
        remaining_max=max(left),
        remaining_detected_min=min(kept),
        remaining_detected_max=max(kept),
        lost_pairs=lost,
        detection_lost_pairs=lost_d,
        flipped_pairs=flips,
        positive=pos,
        negative=neg,
        zero=11 - pos - neg,
        status=status,
    )
    return result, loo, left, kept


def _details(values, support, detected):
    rows = [
        dict(
            pair=k,
            contributions={},
            without={},
            supported={},
            detected={},
            remaining={},
            remaining_detected={},
        )
        for k in PIDS
    ]
    terms = {}
    for k, x in values.items():
        terms[k], loo, left, kept = _range(x, support[k], detected[k])
        for i, r in enumerate(rows):
            r["contributions"][k] = x[i]
            r["without"][k] = loo[i]
            r["supported"][k] = support[k][i]
            r["detected"][k] = detected[k][i]
            r["remaining"][k] = left[i]
            r["remaining_detected"][k] = kept[i]
    return terms, rows


def composition():
    """Per-class change in donor percentages. Every donor counts in both means."""
    counts = _index()[2]
    output = []
    for r in previous.composition():
        support = [r["status"] == "observed"] * 11
        delta = []
        detected = []
        for pid in PIDS:
            n1, n2, t1, t2, _ = counts[pid, r["lineage"]]
            delta.append(100 * (n1 / t1 - n2 / t2))
            detected.append(n1 + n2 > 0)
        estimates, rows = _details(
            {"delta_pp": delta}, {"delta_pp": support}, {"delta_pp": detected}
        )
        output.append(
            dict(r, unit="percentage points", donors=11, retained=10, terms=estimates, rows=rows)
        )
    return output


def _inputs(gene):
    ref = previous.query(gene)
    idx, by_name, counts = _index()
    info = dict(
        gene=ref["gene"],
        symbol=ref["symbol"],
        study=ref["study"],
        source=ref["source"],
        source_url=ref["source_url"],
        scope=SCOPE,
        key=KEY,
        parent_model=previous.KEY,
        unit=UNIT,
        donors=11,
        retained=10,
        status=ref["status"],
        reason=ref["reason"],
    )
    if (ref["gene"] in by_name) != (ref["status"] == "tested"):
        raise ValueError("Unexpected test membership.")
    if ref["status"] != "tested":
        return info, {}, {}
    block, pos = divmod(by_name[ref["gene"]], idx["blocksize"])
    rec = _block(block)
    labels = {r["lineage"]: r["label"] for r in ref["rows"]}
    all_rows = {}
    for j, k in enumerate(idx["order"]):
        records = []
        for i, pid in enumerate(PIDS):
            n1, n2, t1, t2, state = counts[pid, k]
            sum1, sum2 = _RECORD.unpack_from(rec, ((pos * 11 + i) * 19 + j) * _RECORD.size)
            delta = sum1 / t1 - sum2 / t2
            present = n1 + n2 > 0
            both = n1 > 0 and n2 > 0
            allowed = state == "eligible"
            one = state == "one_sided"
            sparse = state == "sparse"
            c = w = 0.0
            if both:
                y1, y2 = sum1 / n1, sum2 / n2
                c = (n1 / t1 - n2 / t2) * (y1 + y2) / 2
                w = (n1 / t1 + n2 / t2) * (y1 - y2) / 2
            parts = (
                delta,
                c if allowed else 0.0,
                w if allowed else 0.0,
                delta if one else 0.0,
                delta if sparse else 0.0,
                c,
                w,
            )
            mask = (present, allowed, allowed, one, sparse, both, both)
            records.append((parts, mask, sum1 + sum2 > 0))
        all_rows[k] = records
    return info, labels, all_rows


def _summarize(info, labels, all_rows, lineage):
    result = dict(
        info,
        lineage=lineage,
        label="All named profiles" if lineage == "All" else labels[lineage],
        terms={},
        rows=[],
    )
    if not all_rows:
        return result
    selected = list(all_rows.values()) if lineage == "All" else [all_rows[lineage]]
    values = {f: [] for f in TERMS}
    supports = {f: [] for f in TERMS}
    detections = {f: [] for f in TERMS}
    for group in zip(*selected):
        for i, k in enumerate(TERMS):
            values[k].append(math.fsum(r[0][i] for r in group))
            supports[k].append(any(r[1][i] for r in group))
            detections[k].append(any(r[1][i] and r[2] for r in group))
    result["terms"], result["rows"] = _details(values, supports, detections)
    return result


def query(gene, lineage="All"):
    """Any tested S362 gene and All or one of 19 observed lineage codes."""
    if lineage != "All" and lineage not in _index()[0]["order"]:
        raise ValueError("Choose an observed lineage or All.")
    info, labels, raw = _inputs(gene)
    if not raw and lineage != "All":
        labels = {c["lineage"]: c["label"] for c in previous.composition()}
    return _summarize(info, labels, raw, lineage)


def _table(items, gene=""):
    buf = io.StringIO()
    writer = csv.writer(buf, delimiter="\t", lineterminator="\n")
    writer.writerow(
        [
            "study",
            "comparison",
            "gene",
            "lineage",
            "label",
            "term",
            "unit",
            "full_n",
            "full_mean",
            "support",
            "detected",
            "nonzero",
            "omitted_pair",
            "pair_value",
            "pair_supported",
            "pair_detected",
            "retained_n",
            "retained_mean",
            "retained_support",
            "retained_detected",
            "raw_range_low",
            "raw_range_high",
            "direction_status",
            "supported_low",
            "supported_high",
            "estimate_if_supported",
        ]
    )
    for item in items:
        for k, t in item["terms"].items():
            fixed = [
                "GEO/GSE266616",
                "CD terminal ileum, inflamed minus adjacent",
                gene,
                item["lineage"],
                item["label"],
                k,
                item["unit"],
                11,
                t["estimate"],
                t["support"],
                t["detected"],
                t["nonzero"],
            ]
            for r in item["rows"]:
                writer.writerow(
                    [
                        *fixed,
                        r["pair"],
                        r["contributions"][k],
                        int(r["supported"][k]),
                        int(r["detected"][k]),
                        10,
                        r["without"][k],
                        r["remaining"][k],
                        r["remaining_detected"][k],
                        t["low"],
                        t["high"],
                        t["status"],
                        t["supported_low"],
                        t["supported_high"],
                        r["without"][k] if r["remaining"][k] else "",
                    ]
                )
    return buf.getvalue().encode()


def gene_tsv(gene):
    info, labels, raw = _inputs(gene)
    if not raw:
        raise ValueError("No paired expression decomposition for this gene.")
    return _table((_summarize(info, labels, raw, k) for k in ("All", *labels)), info["symbol"])


def composition_tsv():
    return _table(composition())
