"""Read-only, offline cross-study filters for two distinct Crohn ileum contrasts."""

from bisect import bisect_left
from functools import lru_cache
from hashlib import sha256
from pathlib import Path
import gzip, json, os, re
from ._digest import SHA256
from .rules import (
    BASIC,
    HEADER,
    MODELS,
    CUTOFF,
    CRITERIA,
    SCOPES,
    SUPPORT,
    DIRECTIONS,
    ORDERS,
    FLAGS,
    FIELDS,
    STAT,
    PAIRS,
)

D = Path(__file__).resolve().parent
TSV = D / "genes382.tsv"
SIZE = 25870
CHUNK = 128 * 1024
_SCOPE = "CD_paired_ileum_382"
_TIP = "Two project contrasts. GEO counts and v2 reuse GSE134809. No pooled test."
SUPPORT_KEYS = {
    "both": "sens_both",
    "same": "sens_same",
    "p": "sens_p",
    "q": "sens_q",
    "opposite": "sens_opposite",
    "missing": "sens_missing",
    "all": "all",
    **{k: "sens_" + k for k in SUPPORT if k.startswith(("geo_", "v2_"))},
}


def _signature(f):
    s = os.fstat(f.fileno())
    return s.st_dev, s.st_ino, s.st_size, s.st_mtime_ns, s.st_ctime_ns


@lru_cache(maxsize=1)
def _static():
    # This cache contains only the fixed public order, offsets, masks and source metadata.
    raw = (D / "index382.json.gz").read_bytes()
    if sha256(raw).hexdigest() != SHA256:
        raise ValueError("Rebuild the public index.")
    index = json.loads(gzip.decompress(raw))
    if (
        index["version"] != 1
        or index["cutoff"] != CUTOFF
        or len(index["genes"]) != SIZE
        or len(index["offsets"]) != SIZE + 1
        or set(index["models"]) != set(MODELS)
        or index["models"]["atlas"]["source"] == index["models"]["s362"]["source"]
        or any(
            index["models"][m]["source"] != index["models"]["atlas"]["source"]
            for m in ("geo", "v2")
        )
    ):
        raise ValueError("Mismatched ileum model set.")
    index["masks"] = {k: int(v, 16) for k, v in index["masks"].items()}
    for k in ("p", "q"):
        index["masks"]["opposite_" + k] = index["masks"].get("opposite", 0) & index["masks"].get(
            "both_" + k, 0
        )
    h = sha256()
    with TSV.open("rb") as f:
        index["signature"] = _signature(f)
        while block := f.read(CHUNK):
            h.update(block)
        if (
            h.hexdigest() != index["tsv"]
            or f.tell() != index["offsets"][-1]
            or _signature(f) != index["signature"]
        ):
            raise ValueError("Rebuild the public table.")
    return index


def _open(index):
    f = TSV.open("rb")
    if index["signature"] != _signature(f):
        f.close()
        raise ValueError("Public data changed. Recheck the index.")
    return f


def _counts(m, subset):
    def count(k):
        return (subset & m.get(k, 0)).bit_count()

    def sens(prefix):
        return {
            k: count(prefix + "_" + ("both" if k == "tested" else k))
            for k in ("tested", "missing", "same", "opposite", "zero", "p", "q")
        }

    def model(k):
        return {
            t: count(k + "_" + t)
            for t in ("tested", "p", "q", "filtered_by_expression", "outside_common_measurements")
        }

    c = {
        k: count(k)
        for k in (
            "both",
            "same",
            "same_up",
            "same_down",
            "opposite",
            "zero",
            "missing",
            "atlas_only",
            "s362_only",
            "neither",
            "atlas_up",
            "atlas_down",
            "primary_q",
            "both_p",
            "both_q",
            "p",
            "q",
            "p_only",
        )
    }
    return dict(
        total=subset.bit_count(),
        **c,
        opposite_p=(subset & m.get("both_p", 0) & m.get("opposite", 0)).bit_count(),
        opposite_q=(subset & m.get("both_q", 0) & m.get("opposite", 0)).bit_count(),
        by_model={k: model(k) for k in MODELS},
        geo=sens("sens_geo"),
        v2=sens("sens_v2"),
        variants=sens("sens"),
    )


def summary():
    """Denominators over the complete reference atlas symbol index and over the 104 selected hits."""
    i = _static()
    m = i["masks"]
    return dict(
        key=_SCOPE,
        studies=2,
        cutoff=CUTOFF,
        models={k: dict(i["models"][k]) for k in MODELS},
        counts=_counts(m, m["all"]),
        primary_q=_counts(m, m["primary_q"]),
        note=_TIP,
        version=1,
    )


def _read(row):
    data = dict(zip(HEADER, row.decode().rstrip("\n").split("\t"), strict=True))
    out = {k: data[k] for k in BASIC}
    out["tested_studies"] = int(out["tested_studies"])
    for k in FLAGS:
        out[k] = None if out[k] == "" else out[k] == "1"
    for k in MODELS:
        q = {x: data[k + "_" + x] or None for x in FIELDS}
        for x in STAT:
            if q[x] is not None:
                q[x] = float(q[x])
        for x in PAIRS:
            if q[x] is not None:
                q[x] = int(q[x])
        q["url"] = data["s362_url" if k == "s362" else "atlas_url"]
        out[k] = q
    return out


def _term(g, empty):
    if not isinstance(g, str) or len(g) > 100:
        raise ValueError("Use one gene symbol.")
    g = g.strip()
    if not (empty and not g) and not re.fullmatch(r"[A-Za-z0-9_.-]{1,60}", g):
        raise ValueError("Use one gene symbol.")
    return g.upper()


def gene(symbol):
    """One public table row. Outside-index symbols are explicitly distinguished."""
    g = _term(symbol, False)
    if not g[0].isalnum():
        raise ValueError("Use one gene symbol.")
    i = _static()
    j = bisect_left(i["genes"], g)
    if j < SIZE and i["genes"][j] == g:
        with _open(i) as f:
            f.seek(i["offsets"][j])
            row = _read(f.readline())
            if row["gene"] != g:
                raise ValueError("Inconsistent gene index.")
            return row
    return dict(
        gene=g,
        symbol=None,
        coverage="outside_gene_index",
        tested_studies=0,
        direction="untested",
        support="primary_untested",
        geo_support="primary_untested",
        v2_support="primary_untested",
        **dict.fromkeys(FLAGS),
        **{
            k: {
                **dict.fromkeys(FIELDS),
                **dict(status="untested", reason="outside_gene_index", url=None),
            }
            for k in MODELS
        },
    )


def _select(criterion, scope, direction, support, search):
    for v, choices in (
        (criterion, CRITERIA),
        (scope, SCOPES),
        (direction, DIRECTIONS),
        (support, SUPPORT),
    ):
        if not isinstance(v, str) or v not in choices:
            raise ValueError("Invalid ileum comparison filter.")
    term = _term(search, True)
    i = _static()
    m = i["masks"]
    use = m[scope] & m.get(criterion, 0) & m.get(SUPPORT_KEYS[support], 0)
    if direction != "all":
        use &= m.get("atlas_" + direction, 0)
    if term:
        bits = bytearray((SIZE + 7) // 8)
        for j, g in enumerate(i["genes"]):
            if term in g:
                bits[j // 8] |= 1 << (j % 8)
        use &= int.from_bytes(bits, "little")
    return i, use


def _indices(i, use, sort):
    bits = use.to_bytes((SIZE + 7) // 8, "little")
    if not use:
        return
    for j in i["order"][sort]:
        if bits[j // 8] & (1 << (j % 8)):
            yield j


def query(
    criterion="both",
    *,
    scope="all",
    direction="all",
    support="all",
    search="",
    sort="atlas",
    limit=20,
    offset=0,
):
    """Page of public rows. No query, user text or response is retained."""
    if type(limit) is not int or type(offset) is not int or not 1 <= limit <= 100 or offset < 0:
        raise ValueError("Select a page size of 1–100 and a non-negative offset.")
    if not isinstance(sort, str) or sort not in ORDERS:
        raise ValueError("Invalid sort.")
    i, use = _select(criterion, scope, direction, support, search)
    result = summary()
    n = use.bit_count()
    result.update(
        scope=scope,
        criterion=criterion,
        direction=direction,
        support=support,
        sort=sort,
        matches=n,
        limit=limit,
        offset=offset,
        selected=_counts(i["masks"], use),
        rows=[],
        next_offset=offset + limit if offset + limit < n else None,
    )
    if offset < n:
        with _open(i) as f:
            for pos, j in enumerate(_indices(i, use, sort)):
                if pos < offset:
                    continue
                f.seek(i["offsets"][j])
                row = _read(f.readline())
                if row["gene"] != i["genes"][j]:
                    raise ValueError("Inconsistent gene index.")
                result["rows"].append(row)
                if len(result["rows"]) >= limit:
                    break
    return result


def _ranges(i, use, sort):
    """Coalesce adjacent public rows and include the header, even for an empty result."""
    offsets = i["offsets"]
    if sort == "gene" and use == i["masks"]["all"]:
        yield 0, offsets[-1]
        return
    a, b = 0, offsets[0]
    for j in _indices(i, use, sort):
        if offsets[j] != b:
            yield a, b
            a = offsets[j]
        b = offsets[j + 1]
    yield a, b


def download(
    criterion="all", *, scope="all", direction="all", support="all", search="", sort="gene"
):
    """Return (content length, iterator of UTF-8 TSV bytes). No page limit."""
    if not isinstance(sort, str) or sort not in ORDERS:
        raise ValueError("Invalid sort.")
    i, use = _select(criterion, scope, direction, support, search)
    pieces = tuple(_ranges(i, use, sort))

    def stream():
        with _open(i) as f:
            buf = bytearray()
            for a, b in pieces:
                f.seek(a)
                while b > a:
                    packet = f.read(min(b - a, CHUNK - len(buf)))
                    if not packet:
                        raise ValueError("Truncated public table.")
                    buf.extend(packet)
                    a += len(packet)
                    if len(buf) == CHUNK:
                        yield bytes(buf)
                        buf.clear()
            if buf:
                yield bytes(buf)

    with _open(i):
        pass
    return sum(b - a for a, b in pieces), stream()


def tsv(criterion="all", **filters):
    """UTF-8 TSV bytes. Prefer download() for large streamed exports."""
    return b"".join(download(criterion, **filters)[1])
