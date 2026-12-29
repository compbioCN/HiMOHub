"""Render the recurrent programs from the retained factor and tissue estimates."""

import os
from pathlib import Path

import openpyxl as xl
import pymupdf as pdf

source = Path(os.environ["HIMO_SOURCE"]) / "Fig2.xlsx"
workbook = xl.load_workbook(source, read_only=True)


def data(sheet):
    gen = workbook[sheet].values
    header = next(gen)
    return [dict(zip(header, row)) for row in gen]


def keyed(sheet, key="short"):
    rows = data(sheet)
    res = {r[key]: r for r in rows}
    assert len(rows) == len(res)
    return res


# Three representative genes per program, including the defining pair of each
# eponymous program. Their identities and vote counts are checked against source data.
programs = [
    ("IFN response", "IFN response", "IFI44L IFI27 CXCL10"),
    ("S100 response", "S100 response", "S100A12 S100A8 S100A9"),
    ("Vascular response", "ICAM1-associated", "ICAM1 TNFAIP2 SOCS3"),
    ("Early response", "Immediate early", "CXCL8 CCL3 IL1B"),
    ("CHI3L2 response", "CHI3L2-associated", "CHI3L2 ANXA1 GBP2"),
    ("IL4I1 / IDO1", "IL4I1 / IDO1", "IL4I1 IDO1 CCL22"),
    ("Cell cycle", "Mitotic cell cycle", "TOP2A MKI67 RRM2"),
    ("OSM / HBEGF", "OSM / HBEGF", "OSM HBEGF AREG"),
    ("Scavenger receptors", "Scavenger receptors", "MSR1 CD163 MRC1"),
    ("Cell stress", "Cellular stress", "GADD45B FOS HSPA1A"),
    ("Cytotoxicity", "Cytotoxicity", "CD3D GZMB PRF1"),
]
contexts = [
    "SLE blood",
    "SSc blood",
    "Sepsis blood",
    "SjD blood",
    "Still blood",
    "COPD blood",
    "SLE PBMC",
    "Sepsis PBMC",
    "PsO skin",
    "ADerm skin",
    "SSc skin",
    "DM skin",
    "HS skin",
    "UC colon",
    "CD colon",
    "CD ileum",
    "UC gut",
    "DM muscle",
    "RA synovium",
    "Perio gingiva",
    "IgAN kidney",
    "MASH liver",
]
labels = {"ADerm skin": "AtD skin", "Still blood": "Still’s blood"}
head = keyed("ABC | Program key")
genes = {(r["short"], r["gene"]): r for r in data("A | Consensus genes")}
bulk = keyed("B | Bulk programs")
hits = keyed("B | Plotted programs")
assert len(genes) == 1370 and len(head) == 85 and len(bulk) == 77
assert len(hits) == 11 and set(hits) == {r[0] for r in programs} == {
    s for s, p in bulk.items() if p["direction"] == 1 and p["q"] < 0.05
}
tests = data("B | Bulk contexts")
tissue = {(r["short"], r["setting"]): r for r in tests if r["short"] in hits}
assert len(tests) == 2629 and len(tissue) == 534
assert set(contexts) == {c for (s, c), r in tissue.items() if r["q"] < 0.05}
assert len(set(c for s, c in tissue)) == 56
cell = keyed("C | Heat map")
classes = keyed("C | Class key", "label")
assert len(classes) == 33
donor = data("BC | Donor recurrence")
assert len(donor) == 3034
replicated = {
    r["short"] for r in donor if r["q"] < 0.05 and r["direction"] == "higher"
} & set(hits)
assert (
    replicated
    == {s for s in hits if hits[s]["diamond"]}
    == {"IFN response", "S100 response"}
)
z_raw = {(r["short"], r["lineage"]): r for r in data("C | Unclipped scores")}


def change(s, c):
    r = tissue.get((s, c))
    if r is None:
        return None
    return r["direction"] if r["q"] < 0.05 else 0


for s, lab, markers in programs:
    n = sum(change(s, c) == 1 for c in contexts)
    assert n == hits[s]["up_contexts"] == bulk[s]["up_contexts"]
    assert hits[s]["q"] == bulk[s]["q"]
    for g in markers.split():
        r = genes[s, g]
        assert (
            r["sources"] == head[s]["sources"]
            and abs(r["share"] - r["votes"] / r["sources"]) < 1e-7
        )
    for k, identity in classes.items():
        z = z_raw[s, identity["lineage"]]["z"]
        assert abs(max(-1.3, min(3, z)) - cell[s][k]) < 1e-7


W, H = 518.74, 652
d = pdf.open()
p = d.new_page(width=W, height=H)
fonts = {}
for key, filename in [("reg", "ARIAL.TTF"), ("bold", "ARIALBD.TTF")]:
    path = Path(os.environ["ARIAL_DIR"]) / filename
    p.insert_font(fontname=key, fontfile=str(path))
    fonts[key] = pdf.Font(fontfile=str(path))


def color(h):
    if type(h) == tuple:
        return h
    return tuple(int(h[i : i + 2], 16) / 255 for i in (0, 2, 4))


def text(x, y, t, sz=9, b=False, align="l", vertical=False):
    key = "bold" if b else "reg"
    font = fonts[key]
    t = str(t)
    assert sz >= 9
    w = font.text_length(t, fontsize=sz)
    assert all(font.has_glyph(ord(ch)) for ch in t), t
    if vertical:
        assert y - w >= 0 and x + sz * 0.5 < W
        x += sz * 0.34
    else:
        x -= w * {"l": 0, "c": 0.5, "r": 1}[align]
        assert x >= 0 and x + w < W and y <= H, (x, y, t, w)
    p.insert_text(
        (x, y),
        t,
        fontsize=sz,
        fontname=key,
        color=(0, 0, 0),
        rotate=90 if vertical else 0,
    )
    return w


def rect(x, y, w, h, he):
    p.draw_rect((x, y, x + w, y + h), width=0, color=None, fill=color(he))


def dot(x, y, r, he):
    p.draw_circle((x, y), r, width=0, color=None, fill=color(he))


def diamond(x, y):
    p.draw_polyline(
        [(x, y - 4.1), (x + 4.1, y), (x, y + 4.1), (x - 4.1, y)],
        closePath=True,
        width=0,
        color=None,
        fill=color(purple),
    )


def title(y, letter, label):
    text(2, y + 1, letter, 14, True)
    text(21, y, label, 11, True)


def zcolor(z):
    a = abs(z) / (-lo if z < 0 else hi)
    return tuple(1 - (1 - u) * a for u in color(blue if z < 0 else "B53438"))


def sci(x):
    a, e = ("%0.1e" % x).split("e")
    return a + " × 10", str(int(e)).replace("-", "−")


blue = "276D9F"
red = "E05F48"
green = "60A897"
purple = "726BAE"
neutral = "E7ECF1"
lo, hi = -1.3, 3.0
left = 104
end = W - 4
pitch = 13.25
# A. Loadings and independent study origins. Bars and labelled dots share rows.
title(14, "A", "11 recurrent programs among 77 tested")
text(278, 14, "Gene support", 9.3, True)
for x, prob in zip((364, 414, 465), (0.25, 0.5, 1)):
    dot(x, 10.8, 5.1 * prob**0.5, blue)
    text(x + 8, 14, f"{prob:.0%}")
top = 39
unit = 4.85
text(left, 30, "Discovery sources", 10, True)
text(300, 30, "Representative genes", 10, True)
for i, (s, lab, markers) in enumerate(programs):
    y = top + i * pitch + 4
    n = head[s]["sources"]
    text(left - 6, y + 3.1, lab, 9.25, i < 2, "r")
    rect(left, y - 3.9, n * unit, 7.8, green)
    text(left + n * unit + 4, y + 3.1, n, 9)
    for j, g in enumerate(markers.split()):
        x = 305 + 73.5 * j
        dot(x, y, 5.1 * genes[s, g]["share"] ** 0.5, blue)
        text(x + 9, y + 3.1, g, 9.25)
# B. Signed partial-conjunction tests by diagnosis and site.
title(205, "B", "Changes in bulk tissue across diseases")
diamond(336, 201.7)
text(345, 205, "Also recurrent in donor analyses", 9.25)
for x, fill, lab in [
    (104, red, "Higher"),
    (165, blue, "Lower"),
    (222, neutral, "Not significant"),
    (315, None, "Not tested"),
]:
    if fill:
        rect(x, 212, 9, 9, fill)
    else:
        text(x + 4.5, 219.8, "–", 10, False, "c")
    text(x + 13, 220, lab, 9.25)
top = 291
dx = 13.38
for j, c in enumerate(contexts):
    text(left + dx * (j + 0.5), top - 4, labels.get(c, c), 9.2, False, "l", True)
text(417, top - 15, "Higher", 9.2, True, "c")
text(417, top - 4, "(n)", 9.2, True, "c")
text(478, top - 15, "Cross-system", 9.2, True, "c")
text(478, top - 4, "BH q", 9.2, True, "c")
for i, (s, lab, markers) in enumerate(programs):
    y = top + i * pitch
    text(left - 13, y + pitch * 0.5 + 3.1, lab, 9.1, i < 2, "r")
    if s in replicated:
        diamond(left - 6.5, y + pitch * 0.5)
    for j, c in enumerate(contexts):
        a = change(s, c)
        x = left + dx * j
        if a is None:
            text(x + dx * 0.5, y + pitch * 0.5 + 3.1, "–", 10, False, "c")
        else:
            rect(
                x + 0.45,
                y + 0.45,
                dx - 0.9,
                pitch - 0.9,
                {1: red, -1: blue, 0: neutral}[a],
            )
    text(417, y + pitch * 0.5 + 3.1, hits[s]["up_contexts"], 9.4, True, "c")
    a, e = sci(hits[s]["q"])
    text(487, y + pitch * 0.5 + 4.3, a, 9.4, False, "r")
    text(487.5, y + pitch * 0.5 + 0.6, e, 9, False, "l")
# C. Within-program z scores, pooled across scored profiles.
title(459, "C", "Program activity across 33 cell classes")
text(277, 459, "Within-program z score", 9.3, True)
for i in range(105):
    z = lo + (hi - lo) * i / 104
    rect(403 + i, 450, 1.1, 9, zcolor(z))
for z, t in [(lo, "−1.3"), (0, "0"), (hi, "3")]:
    text(403 + 105 * (z - lo) / (hi - lo), 470, t, 9, False, "c")
top = 501
dx = (end - left) / 33
for j, k in enumerate(classes):
    text(left + dx * (j + 0.5), top - 4, k, 9.2, False, "l", True)
for i, (s, lab, markers) in enumerate(programs):
    y = top + i * pitch
    text(left - 6, y + pitch * 0.5 + 3.1, lab, 9.25, i < 2, "r")
    for j, k in enumerate(classes):
        rect(left + dx * j + 0.25, y + 0.25, dx - 0.5, pitch - 0.5, zcolor(cell[s][k]))
d.set_metadata(
    {"title": "Recurrent transcriptional programs across inflammatory diseases"}
)
d.subset_fonts()
d.save("Fig2.pdf", deflate=True, garbage=4)
d.close()
with pdf.open("Fig2.pdf") as check:
    p = check[0]

    spans = [
        s
        for b in p.get_text("dict")["blocks"]
        if "lines" in b
        for l in b["lines"]
        for s in l["spans"]
    ]

    assert all(
        "Arial" in t["font"] and t["size"] >= 9 and t["color"] == 0 for t in spans
    )
    assert not p.get_images()
