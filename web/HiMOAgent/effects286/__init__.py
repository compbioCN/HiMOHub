"""Read-only, within-comparison estimates for two verified public intestinal studies."""

import gzip
import hashlib
import json
import math
import re
import struct
import zlib
from functools import lru_cache
from pathlib import Path
from urllib.parse import urlencode

D = Path(__file__).resolve().parent
BINARY = D / "effects286.bin"
INDEX = D / "index286.json.gz"
BLOCK = 24
# Two finite donor counts, two means, two-sided 95% half-width, P and full-comparison BH q.
RECORD = struct.Struct("<BB5d")
NOTE = (
    "Each study uses its deposited scale. Do not compare absolute effect sizes across platforms. "
    "Overlapping groups are not independent replications."
)


def partition(one, two, paired):
    # Identity-free digest of exact matrix columns, grouping and (where applicable) pairing.
    a, b = [[sorted(int(i) for i in g) for g in side] for side in (one, two)]
    if paired and len(a) != len(b):
        raise ValueError("Unmatched pairs in comparison.")
    value = sorted(zip(a, b)) if paired else [sorted(a), sorted(b)]
    return hashlib.sha256(
        json.dumps([bool(paired), value], separators=(",", ":")).encode()
    ).hexdigest()


@lru_cache(maxsize=1)
def _index():
    manifest = json.loads(gzip.decompress(INDEX.read_bytes()))
    if (manifest["schema"], manifest["record"], manifest["block"], manifest["size"]) != (
        1,
        RECORD.format,
        BLOCK,
        BINARY.stat().st_size,
    ):
        raise RuntimeError("Check the intestinal comparison index version.")
    for study in manifest["studies"]:
        symbols = study["symbols"]
        study["positions"] = {g.upper(): i for i, g in enumerate(symbols)}
        if len(study["positions"]) != len(symbols):
            raise RuntimeError("Ambiguous gene in the intestinal comparison index.")
    return manifest


@lru_cache(maxsize=16)
def _block(study_index, block_id):
    study = _index()["studies"][study_index]
    offset, length, digest = study["blocks"][block_id]
    with BINARY.open("rb") as f:
        f.seek(offset)
        packed = f.read(length)
    if len(packed) != length or hashlib.sha256(packed).hexdigest() != digest:
        raise RuntimeError("The intestinal comparison index failed verification.")
    buf = zlib.decompress(packed)
    n = min(BLOCK, len(study["symbols"]) - BLOCK * block_id)
    if len(buf) != n * len(study["comparisons"]) * RECORD.size:
        raise RuntimeError("Incomplete comparison block.")
    return buf


def _row(base, reverse, symbol, pos, probes, values):
    r = base.copy()
    if reverse:
        for a, b in (
            ("a", "b"),
            ("label1", "label2"),
            ("donors1", "donors2"),
            ("columns1", "columns2"),
        ):
            r[a], r[b] = r[b], r[a]
    r.update(
        symbol=symbol,
        gene_row=None if pos is None else pos + 1,
        probes=probes,
        n1=None,
        n2=None,
        mean1=None,
        mean2=None,
        effect=None,
        lo=None,
        hi=None,
        p=None,
        q=None,
        reason="",
        status="tested",
        plot=None,
    )
    common = dict(idx=r["idx"], key=r["key"], field=r["field"])
    detail = dict(common, mode="contrast", selected=r["key"], level="gene", a=r["a"], b=r["b"])
    if values is None:
        r.update(status="unmapped", reason="No mapped gene row in this matrix.")
    else:
        r["plot"] = "/assay?" + urlencode(dict(common, mode="expression", gene=symbol))
        n1, n2, m1, m2, halfwidth, p, q = values
        if reverse:
            n1, n2, m1, m2 = n2, n1, m2, m1
        r.update(n1=n1, n2=n2)
        if math.isfinite(p):
            effect = m1 - m2
            r.update(
                mean1=m1,
                mean2=m2,
                effect=effect,
                lo=effect - halfwidth,
                hi=effect + halfwidth,
                p=p,
                q=q,
            )
            detail["rows"] = pos + 1
        else:
            reason = (
                (
                    "Fewer than three complete pairs."
                    if r["paired"]
                    else "Fewer than three observed donors in at least one group."
                )
                if min(n1, n2) < 3
                else ("No positive finite variance estimate for this contrast.")
            )
            r.update(status="untestable", reason=reason)
    r["url"] = "/assay?" + urlencode(detail)
    return r


def lookup(d):
    """Resolve one exact gene symbol across both studies, optionally reversing every contrast."""
    raw = d.get("gene")
    if not isinstance(raw, str) or not re.fullmatch(
        r"[A-Za-z0-9][A-Za-z0-9._-]{0,63}", raw.strip()
    ):
        raise ValueError("Enter one gene symbol, for example S100A8.")
    gene = raw.strip().upper()
    if str(d.get("reverse", "0")) not in ("0", "1"):
        raise ValueError("Choose reverse=0 or reverse=1.")
    reverse = str(d.get("reverse", "0")) == "1"
    rows = []
    for si, study in enumerate(_index()["studies"]):
        pos = study["positions"].get(gene)
        symbol, probes = None, 0
        comparisons = study["comparisons"]
        if pos is not None:
            symbol, probes = study["symbols"][pos], study["probes"][pos]
            block_id, slot = divmod(pos, BLOCK)
            buf = _block(si, block_id)
        for j, base in enumerate(comparisons):
            data = (
                None
                if pos is None
                else RECORD.unpack_from(buf, (slot * len(comparisons) + j) * RECORD.size)
            )
            rows.append(_row(base, reverse, symbol, pos, probes, data))
    return dict(gene=gene, reverse=reverse, scale_note=NOTE, rows=rows)


def install(cached):
    """Install after pathgroups282.install(cached). Other views and downloads are untouched."""
    if getattr(cached, "effects286", False):
        return
    import array59

    svc = cached.svc
    manifest = _index()
    for study in manifest["studies"]:
        k = study["key"]
        meta = array59.ARRAYS[k]
        if (meta["fingerprint"], meta["mapped_genes"], meta["project"], meta["platform"]) != (
            study["fingerprint"],
            len(study["symbols"]),
            "GEO/" + study["project"],
            study["platform"],
        ):
            raise RuntimeError("The microarray annotation changed. Refresh the comparison index.")
        for row, digest in zip(study["comparisons"], study["partitions"], strict=True):
            one, two, s = svc.design(svc.INDEX[k], dict(field=row["field"], a=row["a"], b=row["b"]))
            if (
                str(svc.INDEX[k]["idx"]) != row["idx"]
                or s["missingDonor"]
                or s["unmatched"]
                or s["paired"] != row["paired"]
                or partition(one, two, s["paired"]) != digest
            ):
                raise RuntimeError("The comparison groups changed. Refresh the comparison index.")
    previous = cached.query

    def query(d):
        return lookup(d) if d.get("view") == "effects286" else previous(d)

    cached.query = query
    cached.effects286 = True
