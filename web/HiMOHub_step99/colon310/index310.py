"""Read only one gene's existing GSE179285 results. No patient-level data."""

from pathlib import Path
from functools import lru_cache
from urllib.parse import urlencode
import gzip, hashlib, json, struct
import colon304

D = Path(__file__).resolve().parent
PROJECT = "GSE179285"
KEY = colon304.KEY
WIDTH = struct.Struct("<5d")


@lru_cache(maxsize=1)
def _catalog():
    with gzip.open(D / "meta310.json.gz", "rt") as f:
        data = json.load(f)
    raw = D / "effects310.bin"
    genes = data["genes"]
    comparisons = data["comparisons"]
    if (
        len(comparisons) != 13
        or len(genes) != 19185
        or raw.stat().st_size != WIDTH.size * len(comparisons) * len(genes)
        or hashlib.sha256((colon304.ROOT / "public304.json").read_bytes()).hexdigest()
        != data["source_sha256"]
    ):
        raise RuntimeError("Recheck the S304 registry before using the S310 results.")
    sha = hashlib.sha256()
    with raw.open("rb") as f:
        while b := f.read(131072):
            sha.update(b)
    if sha.hexdigest() != data["hash"]:
        raise RuntimeError("The S310 result file is inconsistent.")
    return raw, {g.upper(): (i, g) for i, g in enumerate(genes)}, comparisons


def symbol(g):
    if isinstance(g, str) and 0 < len(g) <= 39 and g.isascii():
        return _catalog()[1].get(g.upper(), (0, None))[1]


def available(dx, organ, region="", status="", batches="original"):
    return [
        dict(k)
        for k in _catalog()[2]
        if k["dx"] == dx
        and k["organ"] == organ
        and (not region or k["region"] == region)
        and (not status or k["status"] == status)
        and k["batches"] == batches
    ]


def url(item, g, reverse=False):
    first, second = item["first"], item["second"]
    if reverse:
        first, second = second, first
    return "/assay?" + urlencode(
        dict(
            idx=1028,
            key=KEY,
            selected=KEY,
            field=item["field"],
            mode="contrast",
            level="gene",
            a=first,
            b=second,
            find74=g,
        )
    )


def lookup(gene, dx, organ, *, region="", status="", batches="original", reverse=False):
    """Exact gene only. Return every requested supported comparison, never broaden."""
    g = symbol(gene)
    if not g:
        return []
    raw, order, groups = _catalog()
    i = order[g.upper()][0]
    w = len(groups) * WIDTH.size
    out = []
    with raw.open("rb") as f:
        f.seek(i * w)
        buf = f.read(w)
    for k in available(dx, organ, region, status, batches):
        e, lo, hi, p, q = WIDTH.unpack_from(buf, groups.index(k) * WIDTH.size)
        first, second, n1, n2 = k["first"], k["second"], k["n1"], k["n2"]
        if reverse:
            first, second, n1, n2 = second, first, n2, n1
            e, lo, hi = -e, -hi, -lo
        out.append(
            dict(
                project=PROJECT,
                key=KEY,
                idx=1028,
                gene=g,
                disease=k["dx"],
                tissue=k["organ"],
                field=k["field"],
                segment=k["region"],
                status=k["status"],
                batches=k["batches"],
                common_batches=k["common_batches"],
                case=first,
                ref=second,
                n1=n1,
                n2=n2,
                test_n1=n1,
                test_n2=n2,
                test_unit="measurements",
                units_averaged=False,
                paired=False,
                kind="array",
                method=k["method"],
                scale=k["scale"],
                effect=e,
                lo=lo,
                hi=hi,
                p=p,
                q=q,
                bh_tests=k["tests"],
                effect_status="tested",
                reverse=reverse,
                url=url(k, g, reverse),
                source=colon304.SOURCE,
            )
        )
    return out
