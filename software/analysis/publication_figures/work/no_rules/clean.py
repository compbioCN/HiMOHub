"""Suppress reviewed page-layout strokes in PublicationFigures. Never rasterize a PDF or recolor data."""

from pathlib import Path
import pymupdf as fitz
import csv, collections, re, os, hashlib, shutil

allpages = [*range(32, 50), *range(108, 143)]


def rel(n):
    if n < 40:
        return Path(f"Figures/Fig{n - 31}.pdf")
    if n < 50:
        return Path(f"Extended_Data/EDFig{n - 39}.pdf")
    return Path(f"Supplementary_Figures/SupFig{n - 107}.pdf")


# Only the explicitly reviewed short title rules, rows between groups and non-data dividers.
# Individual drawing IDs refer to PublicationFigures PDF page numbers (1-based). No global color replacement.
specific = {
    32: [602, 624, 639, 690, 730, 755],  # six short category underlines
    34: [*range(1412, 1417)],  # short text underlines
    38: [210],  # heatmap grouping rule
    115: [3607],
    116: [76],
    118: [408, 1789, 1842, 1895],
    125: [54, 156],
    128: [337],
    130: [7],
    133: [327],
    134: [311],
    136: [1102],
}
colors = {
    34: "BFCED6 ADBFCD",
    35: "A6BBC5",
    36: "D5DBE1",
    38: "A6BBC5",
    39: "A6BBC5",
    44: "CAD6DC DBE2E8 DDE3E7",
    46: "9AAEBE",
    49: "BAD0E0 9FC8C3",
    113: "94A3AF",
    115: "C2D5DF DCE4EC D6DFE5",
    122: "CCD8DD",
    127: "D6DDE3",
    132: "CEDBE7",
    135: "D5DBE1",
    137: "CCD8DD",
    142: "CFDDE7",
}
pages = set(specific) | set(colors)


def color(d):
    return "".join("%02X" % round(k * 255) for k in d.get("color") or ())


def ids(n, arts):
    selected = set(specific.get(n, []))
    for j, d in enumerate(arts):
        x, y, u, v = d["rect"]
        if (
            d["type"] == "s"
            and color(d) in colors.get(n, "").split()
            and min(u - x, v - y) < 0.01
            and max(u - x, v - y) > 35
            and d["dashes"] == "[] 0"
        ):
            selected.add(j)
    for i in selected:
        d = arts[i]
        x, y, u, v = d["rect"]
        assert (
            d["type"] == "s"
            and d["dashes"] == "[] 0"
            and min(u - x, v - y) < 0.01
            and max(u - x, v - y) > 35
            and all(v[0] == "l" for v in d["items"])
        ), (n, i, d)
    return sorted(selected)


def tag(d):
    return (
        d["type"],
        tuple(round(x, 3) for x in d["rect"]),
        color(d),
        d.get("width"),
        d.get("dashes"),
        len(d["items"]),
    )


def same(d):
    return {k: v for k, v in d.items() if k != "seqno"}


def footprint(d):
    x, y, r, b = d["rect"]
    return (color(d), round(d["width"], 2), round(x, 1), round(y, 1), round(r, 1), round(b, 1))


def streams(p):
    return sorted({x for x, *_ in p.get_xobjects()} | set(p.get_contents()))


# Tag stroke paint operators with unique RGB codes in a throw-away, in-memory PDF.
# Read the identifiers back from the rendered paths. No tag is written to a manuscript.
pat = re.compile(rb"(?<![^\x00\t\n\f\r ])([Ss])(?=[\x00\t\n\f\r /]|$)")


def trace(p, art, need):
    doc = p.parent
    changed = {}
    lookup = {}
    for x in streams(p):
        data = doc.xref_stream(x)
        if not data:
            continue

        def tag_op(m):
            code = 0x781000 + len(lookup)
            lookup[code] = (x, m.start())
            return (
                b"q "
                + b" ".join(("%.8f" % (c / 255)).encode() for c in code.to_bytes(3, "big"))
                + b" RG "
                + m.group(0)
                + b" Q"
            )

        test = pat.sub(tag_op, data)
        if test != data:
            changed[x] = data
            doc.update_stream(x, test, compress=False)
    try:
        tmp = doc[p.number].get_cdrawings()
        assert len(tmp) == len(art), (p.number, len(tmp), len(art))
        picks = collections.defaultdict(list)
        for j in need:
            assert art[j]["rect"] == tmp[j]["rect"] and art[j]["items"] == tmp[j]["items"]
            code = int(color(tmp[j]), 16)
            if code not in lookup:
                raise ValueError((p.number, j, color(tmp[j])))
            x, k = lookup[code]
            picks[x].append(k)
    finally:
        for x, b in changed.items():
            doc.update_stream(x, b)
    for x, sub in picks.items():
        data = bytearray(changed[x])
        for k in sub:
            assert data[k] in b"Ss"
            data[k] = ord(
                "n"
            )  # end path without painting, all coordinates and graphics state unchanged
        doc.update_stream(x, bytes(data))
    return len(need)


def patch(p, n, strict=True):
    a = p.get_cdrawings()
    sel = ids(n, a)
    assert sel, n
    trace(p, a, sel)
    final = p.get_cdrawings()
    keep = set(sel)
    assert len(final) + len(sel) == len(a), (n, len(final), len(a), len(sel))
    assert all(
        same(a1) == same(a2) for a1, a2 in zip([d for j, d in enumerate(a) if j not in keep], final)
    ), n
    return [footprint(a[j]) for j in sel]


def check_fonts():
    for s, f in [("ARIAL", "Arial Regular"), ("ARIALBD", "Arial Bold")]:
        assert fitz.Font(fontfile=os.environ["ARIAL_DIR"] + "/" + s + ".TTF").name == f
