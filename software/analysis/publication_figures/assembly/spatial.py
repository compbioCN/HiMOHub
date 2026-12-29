"""Create the tissue protein, spatial RNA and paired atlas figure from recorded estimates."""

import math
import os
from pathlib import Path

import openpyxl as xl
import pymupdf as pdf

BASE = Path(os.environ["HIMO_ORIGINAL"])
PROTEINS = Path(os.environ["HIMO_SOURCE"]) / "EDFig6.xlsx"
SPATIAL = Path(os.environ["HIMO_SOURCE"]) / "Fig5.xlsx"
MAPS = BASE / "Submission/Figures/Fig7.pdf"
W = 518.7401733398438
H = 623.0
FONT = [
    pdf.Font(fontfile=os.environ["ARIAL_DIR"] + "/" + file)
    for file in ["ARIAL.TTF", "ARIALBD.TTF"]
]
assert [f.name for f in FONT] == ["Arial Regular", "Arial Bold"], [f.name for f in FONT]


def rgb(hexcode):
    return tuple(v / 255 for v in bytes.fromhex(hexcode))


black, white, light, rule = [rgb(c) for c in ["000000", "FFFFFF", "E3E7EB", "BAC3CC"]]
skin, gut = [rgb(c) for c in ["E05F48", "276D9F"]]
colors = [skin, gut, gut, skin, skin, gut]
studies = ["GSE314158", "GSE283625", "GSE234713", "GSE206391", "GSE202011", "GSE283945"]
labels = ["Skin", "UC", "Mixed", "Skin I", "Skin II", "CD"]
titles = [
    "Tissue protein abundance",
    "Tissue RNA expression",
    "Psoriasis, lesional skin",
    "Ulcerative colitis, colectomy",
    "S100A8/A9 RNA share",
    "IL32 RNA share",
    "IL32 in the atlas",
]


def tables(path):
    wb = xl.load_workbook(path, read_only=True, data_only=True)
    answer = {
        s.title: list(s.values)
        for s in wb
        if s.title
        in {
            "A protein ratios",
            "B RNA effects",
            "EF compartments",
            "E allocation",
            "G paired lineages",
        }
    }
    wb.close()
    return answer


p = tables(PROTEINS)
s = tables(SPATIAL)
hits = sorted(
    [r for r in p["A protein ratios"][1:] if r[22] and r[1] > 0 and r[2] > 0],
    key=lambda r: -r[1],
)
assert len(hits) == 11 and [r[0] for r in hits[:3]] == ["S100A8", "S100A9", "IFI16"]
rna = {r[0]: r + (None,) * (21 - len(r)) for r in p["B RNA effects"][1:]}
for r in hits:
    assert math.isclose(r[1], math.log2(r[3])) and math.isclose(r[2], math.log2(r[6]))
    assert all(f is None or f != 0 for f in rna[r[0]][1:17])
for r in hits[:3]:
    assert rna[r[0]][18] == 16 and math.isclose(rna[r[0]][20], 0.001525878906)
spatial = {(r[1], r[2]): r for r in s["EF compartments"][1:]}
for r in s["E allocation"][1:]:
    assert r[3:6] == spatial["S100A8+A9", r[0]][5:8]
atlas = s["G paired lineages"][1:]
assert [sum(r[3] for r in atlas if r[0] == a) for a in ("Skin", "Intestine")] == [
    85,
    468,
]


def text(x, y, st, size=9, bold=False, align="left"):
    name = "ArialB" if bold else "ArialR"
    width = FONT[int(bold)].text_length(st, fontsize=size)
    x -= width * dict(left=0, center=0.5, right=1)[align]
    assert min(x, W - x - width, y, H - y) >= 0, (st, x, y, width)
    page.insert_text((x, y), st, fontname=name, fontsize=size, color=black)


def line(x, y, x2, y2, c=black, w=0.6, d=None):
    page.draw_line((x, y), (x2, y2), color=c, width=w, dashes=d)


def dot(x, y, c, r=2.8, hollow=False):
    page.draw_circle(
        (x, y),
        r,
        color=c if hollow else white,
        fill=white if hollow else c,
        width=0.95 if hollow else 0.35,
    )


def box(x, y, w, h, c, edge=None):
    page.draw_rect(pdf.Rect(x, y, x + w, y + h), color=edge, width=0.42, fill=c)


def head(i, x, y):
    text(x, y, "ABCDEFG"[i], 14, True)
    text(x + 17.6, y - 0.75, titles[i], 10, True)


def top():
    head(0, 2.84, 13)
    head(1, 244, 13)
    dot(46, 27.8, skin)
    text(52, 31, "Psoriatic skin")
    box(127, 25.2, 5.2, 5.2, gut)
    text(136.5, 31, "UC mucosa")
    x0, x1 = 55, 224
    for tick in range(6):
        x = x0 + tick * (x1 - x0) / 5
        line(x, 40, x, 194, light, 0.48)
        line(x, 194, x, 197)
        text(x, 206, str(2**tick), align="center")
    line(x0, 194, x1, 194)
    text(
        (x0 + x1) * 0.5,
        220,
        "Fold change relative to healthy tissue",
        10,
        align="center",
    )
    dx = 11.4
    base = 291.5
    gap = 5
    text(base + 5 * dx, 31, "Psoriatic skin", bold=True, align="center")
    text(base + 13 * dx + gap, 31, "UC mucosa", bold=True, align="center")
    text(499.7, 31, "q", bold=True, align="center")
    for a, b, extra in [(0, 10, 0), (10, 16, gap)]:
        line(base + a * dx + extra, 35, base + b * dx + extra - 0.7, 35, w=0.55)
    for i, r in enumerate(hits):
        gene = r[0]
        y = 47 + i * 14
        text(x0 - 6, y + 3.2, gene, bold=i < 2, align="right")
        xskin = x0 + r[1] * (x1 - x0) / 5
        xgut = x0 + r[2] * (x1 - x0) / 5
        line(min(xskin, xgut), y, max(xskin, xgut), y, rule, 1)
        if abs(xskin - xgut) < 6:
            shift = 2.1
        else:
            shift = 0
        box(xgut - 2.5, y - 2.5 + shift, 5, 5, gut)
        dot(xskin, y - shift, skin, 2.9)
        text(base - 5, y + 3.2, gene, bold=i < 2, align="right")
        changes = rna[gene]
        for j, val in enumerate(changes[1:17]):
            x = base + j * dx + gap * (j >= 10)
            box(
                x,
                y - 6.65,
                dx - 0.7,
                13.30,
                white if val is None else (skin if val > 0 else gut),
                rule if val is None else None,
            )
        q = changes[20]
        text(
            499.7,
            y + 3.2,
            "–" if q is None else (f"{q:.5f}" if q < 0.01 else f"{q:.3f}"),
            bold=q is not None and q < 0.05,
            align="center",
        )
    for x, st, col in zip(
        [289, 355, 412], ["Higher", "Lower", "No estimate"], [skin, gut, white]
    ):
        box(x, 204, 8, 8, col, rule if col == white else None)
        text(x + 12, 211.5, st)


def middle(crop):
    for i, pos in [(2, 2.84), (3, 266.46)]:
        head(i, pos, 246)
        text(pos + 61, 261, "Cell phenotype", align="center")
        text(pos + 185.5, 261, "S100A8/A9 RNA fraction", align="center")
    page.show_pdf_page(pdf.Rect(0, 264, W, 422), crop, 0, clip=pdf.Rect(0, 420, W, 578))


def bottom():
    for a, offset in enumerate([2.84, 178.84, 355.84]):
        head(a + 4, offset, 442)
    for k, gene in enumerate(["S100A8+A9", "IL32"]):
        o = 176 * k
        x0, x1 = 59 + o, 165 + o

        def tox(z):
            return x0 + (x1 - x0) * (z + 3.1) / 6.6

        dot(o + 15, 457, black, 2.65)
        text(o + 20.5, 460, "CosMx cells")
        dot(o + 82, 457, black, 2.45, True)
        text(o + 87.5, 460, "Visium regions")
        line(tox(0), 469, tox(0), 573, black, 0.65, "[1.2 1.7] 0")
        line(x0, 573, x1, 573)
        for v, lab in [(-2, "0.25"), (0, "1"), (2, "4"), (3, "8")]:
            line(tox(v), 573, tox(v), 576)
            text(tox(v), 585, lab, align="center")
        text(o + 87, 605, "Epithelial / immune odds ratio", 10, align="center")
        for j, study in enumerate(studies):
            r = spatial[gene, study]
            y = 476 + j * 16 + 8 * (j >= 3)
            text(x0 - 5, y + 3.2, f"{labels[j]} ({r[3]})", align="right")
            x, lo, hi = [tox(v) for v in r[5:8]]
            c = colors[j]
            assert x0 <= lo < x < hi <= x1
            line(lo, y, hi, y, c, 1.28)
            for xx in (lo, hi):
                line(xx, y - 2, xx, y + 2, c, 0.85)
            dot(x, y, c, 2.9, j >= 3)
    x0, x1 = 401, 512

    def fx(z):
        return x0 + (x1 - x0) * (z + 9.7) / 10.7

    line(fx(0), 469, fx(0), 573, black, 0.65, "[1.2 1.7] 0")
    line(x0, 573, x1, 573)
    for j in [-9, -6, -3, 0]:
        line(fx(j), 573, fx(j), 576)
        text(fx(j), 585, str(j).replace("-", "−"), align="center")
    text(435, 600, "Epithelial cells − T cells", 10, align="center")
    parts = ["Difference in log", "2", "(1 + CPM)"]
    sizes = [10, 9, 10]
    widths = [FONT[0].text_length(st, fontsize=n) for st, n in zip(parts, sizes)]
    start = 435 - sum(widths) / 2
    for i, st in enumerate(parts):
        text(start, 614 + 2 * (i == 1), st, sizes[i])
        start += widths[i]
    for organ, lab, y, c in [
        ("Skin", "Skin (6)", 492, skin),
        ("Intestine", "Gut (7)", 548, gut),
    ]:
        text(x0 - 5, y + 3.2, lab, align="right")
        placed = []
        for v in sorted(row[8] for row in atlas if row[0] == organ):
            x = fx(v)
            dy = next(
                i
                for i in [0, -6.5, 6.5, -13, 13]
                if all((x - z) ** 2 + (i - j) ** 2 >= 6.4**2 for z, j in placed)
            )
            dot(x, y + dy, c, 3.1)
            placed.append((x, dy))


def clipped(start, stop):
    doc = pdf.open(MAPS)
    p = doc[0]
    if start > 0:
        p.add_redact_annot(pdf.Rect(0, 0, W, start), fill=False)
    p.add_redact_annot(pdf.Rect(0, stop, W, p.rect.height), fill=False)
    p.apply_redactions(images=1, graphics=1, text=0)
    return doc


if __name__ == "__main__":
    doc = pdf.open()
    page = doc.new_page(width=W, height=H)
    for name, ft in zip(("ArialR", "ArialB"), FONT):
        page.insert_font(fontname=name, fontbuffer=ft.buffer)
    top()
    middle(clipped(420, 578))
    bottom()
    doc.set_metadata(
        {
            "title": "Tissue protein abundance and the cellular distribution of inflammatory transcripts"
        }
    )
    doc.subset_fonts()
    doc.save("Fig5.pdf", garbage=4, deflate=True)
