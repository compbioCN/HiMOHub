"""Construct the regional injury and gut–blood figure and its panel-level source tables."""

import os
from math import isclose
from pathlib import Path

import openpyxl as xl
import pymupdf as pdf

OUT = Path.cwd()
BASE = Path(os.environ["HIMO_ORIGINAL"])
PLOTS = BASE / "Submission" / "Figures" / "Fig8.pdf"
SOURCE = Path(os.environ["HIMO_SOURCE"]) / "Fig7.xlsx"
TITLE = "Figure 7 | Joint intensity tracks local intestinal injury and relative IFN bias is shared between gut and blood"
FONT_DIR = Path(os.environ["ARIAL_DIR"])
FONT_PATHS = [FONT_DIR / "ARIAL.TTF", FONT_DIR / "ARIALBD.TTF"]
FONTS = [pdf.Font(fontfile=str(f)) for f in FONT_PATHS]
assert [f.name for f in FONTS] == ["Arial Regular", "Arial Bold"]
BLACK = (0, 0, 0)
WHITE = (1, 1, 1)
SCORES = [
    ("combined", "Joint intensity", (39 / 255, 109 / 255, 159 / 255)),
    ("signed", "Relative IFN bias", (224 / 255, 95 / 255, 72 / 255)),
    ("first", "IFN program", (114 / 255, 107 / 255, 174 / 255)),
    ("second", "ICAM1 program", (92 / 255, 168 / 255, 152 / 255)),
]
COHORTS = ["IBDome", "MSCCR"]
TARGET = ("all", "IFN response", "Vascular response")


def load():
    wb = xl.load_workbook(SOURCE)
    rankings = list(wb["C site ranking"].values)[1:]
    assert len(rankings) == 132
    rows = {(r[0], r[7]): r for r in rankings if r[1:4] == TARGET}
    for i, study in enumerate(COHORTS):
        for key, label, color in SCORES:
            r = rows[study, key]
            assert r[4:7] == [(33, 33, 33), (213, 213, 324)][i]
            assert r[9] <= r[8] <= r[10]
        assert [round(rows[study, k][8] * 100) for k, _, _ in SCORES] == [
            [79, 55, 70, 79],
            [83, 55, 82, 80],
        ][i]
        test = rows[study, "combined_minus_signed"]
        assert isclose(
            test[8], rows[study, "combined"][8] - rows[study, "signed"][8], abs_tol=1e-9
        )
        assert isclose(test[13], [0.07886675113, 5.522334995e-10][i])
    q = 1.0
    for index, row in reversed(
        list(enumerate(sorted(rankings, key=lambda r: r[12]), 1))
    ):
        q = min(q, row[12] * len(rankings) / index)
        assert isclose(q, row[13], rel_tol=1e-8)
    return wb, rows


def copy_plots(page, y):
    # Keep the source plots in their native point coordinates and remove excluded
    # material from the two page streams, including text outside each panel.
    for top, bottom, out_y in [(0, 160, 0), (168, 325, y)]:
        old = pdf.open(PLOTS)
        src = old[0]
        w, h = src.rect.width, src.rect.height
        src.add_redact_annot((0, bottom, w, h), fill=False)
        if top:
            src.add_redact_annot((0, 0, w, top), fill=False)
            for x in (3, 261):
                src.add_redact_annot((x, 172, x + 12, 189), fill=False)
        src.apply_redactions(graphics=1)
        page.show_pdf_page(
            pdf.Rect(0, out_y, w, out_y + bottom - top),
            old,
            0,
            clip=pdf.Rect(0, top, w, bottom),
        )
        old.close()


def draw(rows):
    doc = pdf.open()
    w = 515.905517578125
    y = 327
    page = doc.new_page(width=w, height=y + 175)
    copy_plots(page, y)
    for i, f in enumerate(FONT_PATHS):
        page.insert_font(fontname="Arial" + str(i), fontfile=str(f))

    def text(x, y, label, size=9, bold=False, anchor="center"):
        runs = FONTS[int(bold)].text_length(label, fontsize=size)
        dx = {"left": 0, "center": 0.5, "right": 1}[anchor] * runs
        page.insert_text(
            (x - dx, y),
            label,
            fontname="Arial" + str(int(bold)),
            fontsize=size,
            color=BLACK,
        )

    def line(x, y, X, Y, col=BLACK, width=0.6, dashes=None):
        page.draw_line((x, y), (X, Y), color=col, width=width, dashes=dashes)

    text(3.449, 181, "C", 14, True, "left")
    for i, study in enumerate(COHORTS):
        x = i * w / 2
        people = rows[study, "combined"][4]
        text(x + 139, 180, f"{study}   ·   {people} participants", 10, True)
        q = rows[study, "combined_minus_signed"][13]
        qlabel = " < 0.001" if q < 0.001 else f" = {q:.3f}"
        text(x + 139, 195, "Intensity vs bias, adjusted P" + qlabel, 9)
        start = x + 93.5
        end = x + 219.5

        def pos(rate):
            return start + (end - start) * (rate - 0.30) / 0.7

        line(start, 202, start, 288)
        line(start, 288, end, 288)
        line(pos(0.50), 202, pos(0.50), 288, BLACK, 0.55, "[2.5 2.5] 0")
        for tick in [30, 50, 70, 90]:
            a = pos(tick / 100)
            line(a, 288, a, 291)
            text(a, 300, str(tick))
        for j, (key, label, color) in enumerate(SCORES):
            mean, lo, hi = rows[study, key][8:11]
            cy = 213.5 + j * 21
            text(start - 3, cy + 3, label, 9, False, "right")
            line(pos(lo), cy, pos(hi), cy, color, 1.1)
            for val in (lo, hi):
                line(pos(val), cy - 2, pos(val), cy + 2, color, 0.9)
            cx = pos(mean)
            page.draw_rect(
                (cx - 2.6, cy - 2.6, cx + 2.6, cy + 2.6),
                fill=color,
                color=color,
                width=0.2,
            )
            text(x + 235, cy + 3, f"{mean:.0%}", 9, j < 2)
        text(x + 156.5, 314, "Higher score at the more injured site (%)", 10)
        text(x + 3.449, y + 17.04, "DE"[i], 14, True, "left")
    for x, fill, desc in [
        (165, BLACK, "Adjusted P < 0.05"),
        (274, WHITE, "Adjusted P ≥ 0.05"),
    ]:
        page.draw_circle((x, y + 165), 2.25, color=BLACK, width=0.65, fill=fill)
        text(x + 7, y + 168, desc, 9, False, "left")
    doc.set_metadata({"title": TITLE, "author": "HiMOHub"})
    doc.subset_fonts()
    doc.save(OUT / "Fig7.pdf", garbage=4, clean=True, deflate=True)
    doc.close()
    doc = pdf.open(OUT / "Fig7.pdf")
    p = doc[0]

    assert all("Arial" in f[3] for f in p.get_fonts(full=True))
    assert len(p.get_images()) == 0
    spans = [
        s
        for b in p.get_text("dict")["blocks"]
        for l in b.get("lines", [])
        for s in l["spans"]
    ]

    assert min(s["size"] for s in spans) > 8.99
    assert sorted(s["text"] for s in spans if s["size"] > 11) == list("ABCDE")
    assert all(s["color"] == 0 for s in spans)


if __name__ == "__main__":
    wb, rows = load()
    draw(rows)
