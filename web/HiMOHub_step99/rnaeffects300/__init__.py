"""Read-only exact RNA effects for the frozen S296 clinical comparison collection."""

from functools import lru_cache
from pathlib import Path
from urllib.parse import parse_qsl, urlsplit, urlencode
import gzip
import hashlib
import json
import math
import struct
import zlib

if __package__ and "." in __package__:
    from .. import rnacatalog296 as R
else:
    import rnacatalog296 as R

ROOT = Path(__file__).resolve().parent
INDEX = ROOT / "public300.json.gz"
SOURCE = ROOT / "effects300.bin"
SIZE = 256
# One-based matrix row, observed analysis units, means, CI endpoints and P/BH q.
RECORD = struct.Struct("<IBB6d")


def _key(row):
    return (row["key"], row["field"], row["case"], row["ref"])


def _fingerprint():
    return hashlib.sha256((R.ROOT / "public296.json.gz").read_bytes()).hexdigest()


@lru_cache(maxsize=1)
def _index():
    with gzip.open(INDEX, "rt", encoding="utf-8") as f:
        obj = json.load(f)
    if obj["release"] != _fingerprint() or obj["bytes"] != SOURCE.stat().st_size:
        raise ValueError("RNA matrix catalogue has changed.")
    tables = {tuple(r["key"]): r for r in obj["tables"]}
    if len(tables) != len(obj["tables"]) or set(tables) != {_key(x) for x in R._catalog()[2]}:
        raise ValueError("Matrix groups do not match the source release.")
    return tables


@lru_cache(maxsize=48)
def _read(key, block):
    start, count, digest = _index()[key]["blocks"][block]
    with SOURCE.open("rb") as f:
        f.seek(start)
        b = f.read(count)
    if hashlib.sha256(b).hexdigest() != digest:
        raise ValueError("Corrupt RNA comparison block.")
    data = zlib.decompress(b)
    features = data[SIZE * RECORD.size :].decode("utf-8").split("\t")
    if len(features) != SIZE:
        raise ValueError("Unexpected feature count.")
    return data, features


def _stats(key, j):
    block, position = divmod(j, SIZE)
    buf, features = _read(key, block)
    row, n1, n2, a, b, lo, hi, p, q = RECORD.unpack_from(buf, position * RECORD.size)
    if row == 0:
        return None
    if (
        n1 < 3
        or n2 < 3
        or not 0 <= p <= 1
        or not 0 <= q <= 1
        or p - q >= 1e-15
        or not lo <= a - b <= hi
        or not all(map(math.isfinite, (a, b, lo, hi)))
    ):
        raise ValueError("Unexpected RNA effect.")
    return dict(
        gene_row=row,
        feature=features[position],
        test_n1=n1,
        test_n2=n2,
        mean1=a,
        mean2=b,
        effect=a - b,
        lo=lo,
        hi=hi,
        p=p,
        q=q,
        effect_status="tested",
    )


def _matrix(row, symbols):
    key = _key(row)
    table = _index()[key]
    row.update(table["summary"])
    row.update(
        effect_status="unmapped",
        test_n1=None,
        test_n2=None,
        mean1=None,
        mean2=None,
        feature=None,
        gene_row=None,
    )
    gene = row["gene"]
    if gene not in symbols or row["status"] == "unmapped":
        return
    effect = _stats(key, symbols[gene])
    if effect:
        if (
            row["status"] != "measured"
            or effect["test_n1"] > row["n1"]
            or effect["test_n2"] > row["n2"]
        ):
            raise ValueError("Actual tests exceed verified measurements.")
        row.update(effect)
    else:
        row["effect_status"] = "untestable"
        # Never imply a gene-specific result or restore a nearby substring match.
        u = urlsplit(row["url"])
        row["url"] = (
            u.path + "?" + urlencode([(k, v) for k, v in parse_qsl(u.query) if k != "find74"])
        )


def lookup(gene, disease, tissue, control="any"):
    """Preserve all S296 scope and coverage fields. Add actual test units and full-family statistics.

    status tracks measured coverage. effect_status controls interpretation of evidence.
    test_n1 and test_n2 are null in a row with no estimable or archived test.
    """
    result = R.lookup(gene, disease, tissue, control)
    for row in result["rows"]:
        if row["kind"] == "donor":
            tested = row["status"] == "tested"
            row.update(
                effect_status=row["status"],
                test_n1=row["n1"] if tested else None,
                test_n2=row["n2"] if tested else None,
                test_unit="donors",
                bh_tests=row["genes"],
                method="Donor pseudobulk",
                level="all",
                feature=None,
                gene_row=None,
                mean1=None,
                mean2=None,
            )
        else:
            _matrix(row, R._catalog()[0])
        if row["effect_status"] == "tested":
            row["direction"] = (
                "higher" if row["effect"] > 0 else "lower" if row["effect"] < 0 else "zero"
            )
        else:
            row["direction"] = None
    tested = [r for r in result["rows"] if r["effect_status"] == "tested"]
    result.update(
        tested_rows=len(tested),
        tested_donor_sources=len({r["source"] for r in tested if r["kind"] == "donor"}),
        tested_matrix_studies=len({r["study"] for r in tested if r["kind"] != "donor"}),
    )
    return result
