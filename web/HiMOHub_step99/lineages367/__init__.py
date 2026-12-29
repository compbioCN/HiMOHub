"""Study-local paired composition and descriptive linear decomposition for S362.
Only public, fixed release blocks are cached. No private requests or response history.
"""

import csv
from functools import lru_cache
from hashlib import sha256
import gzip
import io
import json
import math
from pathlib import Path
from struct import Struct
import zlib

if __package__ and "." in __package__:
    from .. import ileum362
else:
    import ileum362

D = Path(__file__).resolve().parent
KEY = "GSE266616_TI_inflamed_vs_adjacent_S367"
SCOPE = "paired_lineage_367"
UNIT = "mean per-cell counts per 10,000 common-panel counts"
PRIMARY = ("composition", "within")
SENSITIVITY = ("sensitive_composition", "sensitive_within")
TERMS = ("mean1", "mean2", *PRIMARY, "one_sided", "sparse", *SENSITIVITY)
PANEL = ("S100A8", "S100A9", "IL1B")
_RECORD = Struct("<8d")
_DIGEST = {
    "index367.json.gz": "eeb9678b3da0423aa02825da230fffa3f71469edb80f32c863b131749753d158",
    "composition367.tsv": "e1fc578b911a5ac24b5dd2c756602a8efae3fef9775ce771059026bdc747db5e",
    "donors367.tsv": "708ac6aaed3cf84b3f3a2a0c66fca1525b9665bb82041edfed120b0b5749f969",
    "examples367.tsv": "8db85d043d4521d7d7f4698cb9c83a1c21d6040ec37775af9b1d67162a04893e",
    "audit367.json": "010512e49f3622d2eb9f3c0a155a42e8b2e300096d978426f00ddbfe4bd19f4d",
}


def _read(name):
    data = (D / name).read_bytes()
    if sha256(data).hexdigest() != _DIGEST[name]:
        raise ValueError("Changed paired composition evidence.")
    return data


@lru_cache(maxsize=1)
def _index():
    t = json.loads(gzip.decompress(_read("index367.json.gz")))
    info = t["summary"]
    data = {g.upper(): j for j, g in enumerate(t["genes"])}
    active = [r for r in t["composition"] if r["status"] == "observed"]
    if (
        len(data) != info["tested_genes"]
        or tuple(t["fields"]) != TERMS
        or len(active) != 19
        or len(t["composition"]) != 33
        or info["model"] != KEY
        or info["parent_model"] != ileum362.KEY
        or tuple(info["panel"]) != PANEL
        or info["source"] != ileum362.SOURCE
        or t["file_size"] != (D / "data367.bin").stat().st_size
    ):
        raise ValueError("Inconsistent S367 lineage release.")
    return t, data, active


@lru_cache(maxsize=16)
def _block(i):
    t, genes, active = _index()
    start, n, digest = t["offsets"][i]
    with (D / "data367.bin").open("rb") as f:
        f.seek(start)
        compressed = f.read(n)
    if sha256(compressed).hexdigest() != digest:
        raise ValueError("Unexpected decomposition block.")
    raw = zlib.decompress(compressed)
    expected = min(t["block_size"], len(genes) - i * t["block_size"])
    if len(raw) != expected * len(active) * _RECORD.size:
        raise ValueError("Invalid decomposition matrix.")
    return raw


def summary():
    """Fresh denominators, methods and exact global composition test."""
    return json.loads(_read("audit367.json"))


def composition():
    """All 33 lineages. Unobserved classes are retained with no tests."""
    return [r.copy() for r in _index()[0]["composition"]]


def composition_tsv():
    return _read("composition367.tsv")


def donors_tsv():
    return _read("donors367.tsv")


def examples_tsv():
    return _read("examples367.tsv")


def query(gene):
    """Retrieve additive donor-mean differences. Never interpret as portions of logFC."""
    main = ileum362.query(gene)
    symbol = main["gene"]
    t, genes, active = _index()
    status = main["status"]
    if (symbol in genes) != (status == "tested"):
        raise ValueError("Paired gene membership changed.")
    result = dict(
        gene=symbol,
        symbol=main["symbol"],
        scope=SCOPE,
        key=KEY,
        model=main,
        study=main["study"],
        source=main["source"],
        source_url=main["source_url"],
        status=status,
        reason=main["reason"],
        donors=11,
        unit=UNIT,
        panel_tested=symbol in PANEL,
        rows=[],
    )
    result.update(
        dict.fromkeys(
            [
                *TERMS,
                "total",
                *(
                    k + "_" + suffix
                    for k in PRIMARY
                    for suffix in ("p", "holm", "positive", "negative")
                ),
            ]
        )
    )
    if status != "tested":
        return result
    block, j = divmod(genes[symbol], t["block_size"])
    raw = _block(block)
    for i, c in enumerate(active):
        row = c.copy()
        row.update(zip(TERMS, _RECORD.unpack_from(raw, (j * len(active) + i) * _RECORD.size)))
        row["total"] = row["mean1"] - row["mean2"]
        if not row["eligible"]:
            row.update(dict.fromkeys(PRIMARY))
        if not row["both"]:
            row.update(dict.fromkeys(SENSITIVITY))
        # Missing split terms indicate no eligible pairs for that lineage.
        # A lineage contribution becomes the net unsplit term in such pairs.
        result["rows"].append(row)
    for k in TERMS:
        result[k] = math.fsum(r[k] for r in result["rows"] if r[k] is not None)
    result["total"] = result["mean1"] - result["mean2"]
    result.update(t["tests"].get(symbol, {}))
    return result


def gene_tsv(gene):
    """One gene, total and 19 lineages. Unavailable component estimates are blank."""
    q = query(gene)
    if q["status"] != "tested":
        raise ValueError("No paired expression decomposition for this gene.")
    common = dict(
        study=q["study"],
        gene=q["symbol"],
        comparison="CD terminal ileum, inflamed minus adjacent",
        paired_donors=11,
        unit=UNIT,
    )
    measure = ["total", *TERMS]
    rows = [
        dict(
            common,
            lineage="All",
            label="All named profiles",
            **{k: q[k] for k in measure},
            composition_p=q["composition_p"],
            composition_holm=q["composition_holm"],
            within_p=q["within_p"],
            within_holm=q["within_holm"],
            component_family="Exploratory, 3 selected genes x 2 terms, Holm"
            if q["panel_tested"]
            else "",
            original_log2FC=q["model"]["effect"],
            original_p=q["model"]["p"],
            original_bh_q=q["model"]["q"],
            original_family=q["model"]["bh_tests"],
        )
    ]
    for r in q["rows"]:
        rows.append(
            dict(
                common,
                **{
                    k: r[k]
                    for k in (
                        "lineage",
                        "label",
                        *measure,
                        "both",
                        "eligible",
                        "sparse_pairs",
                        "one_sided_pairs",
                        "neither",
                    )
                },
            )
        )
    text = io.StringIO()
    w = csv.DictWriter(
        text,
        fieldnames=[*rows[0], "both", "eligible", "sparse_pairs", "one_sided_pairs", "neither"],
        delimiter="\t",
        lineterminator="\n",
    )
    w.writeheader()
    w.writerows(rows)
    return text.getvalue().encode()
