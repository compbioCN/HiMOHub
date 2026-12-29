"""Add reference mapping and the three portal tasks to the atlas plate."""

import os
from pathlib import Path

import openpyxl
import pymupdf as pdf

SUB = Path(os.environ["HIMO_ORIGINAL"]) / "Submission"

wb = openpyxl.load_workbook(
    Path(os.environ["HIMO_SOURCE"]) / "Fig1.xlsx", read_only=True
)
try:
    matches = {
        r[0]: r[3] / r[2] for r in wb["F | Mapping"].values if r[1] == "sameType"
    }

finally:
    wb.close()


def atlas():
    inp = pdf.open(SUB / "Figures/Fig1.pdf")
    out = pdf.open()
    w, h = inp[0].rect.width, inp[0].rect.height
    p = out.new_page(width=w, height=h + 67)
    p.show_pdf_page(inp[0].rect, inp, 0)
    for name, fn in [("Ari", "ARIAL.TTF"), ("AriB", "ARIALBD.TTF")]:
        p.insert_font(fontname=name, fontfile=os.environ["ARIAL_DIR"] + "/" + fn)

    def txt(x, y, text, pt=9, b=False):
        p.insert_text((x, h + y), text, fontname="AriB" if b else "Ari", fontsize=pt)

    txt(5, 15, "F", 14, True)
    for x, title in [
        (21, "Map cells to the atlas"),
        (200, "Score inflammatory programs"),
        (373, "Trace a response to studies"),
    ]:
        txt(x, 15, title, 10, True)
    for x in (180, 354):
        p.draw_line((x, h + 11), (x + 11, h + 11), color=(0.1, 0.34, 0.5), width=1.2)
        p.draw_polyline(
            [(x + 7, h + 7), (x + 11, h + 11), (x + 7, h + 15)],
            color=(0.1, 0.34, 0.5),
            width=1.2,
        )
    txt(21, 29, "Agreement with atlas cell classes")
    for y, lab, frac, col in [
        (42, "Cells", matches["cell"], (0.33, 0.66, 0.59)),
        (55, "Nuclei", matches["nucleus"], (0.43, 0.4, 0.69)),
    ]:
        txt(21, y, lab)
        txt(132, y, f"{frac:.1%}")
        for z, cc in [(1, (0.91, 0.92, 0.94)), (frac, col)]:
            p.draw_rect((54, h + y - 6, 54 + z * 73, h + y), color=None, fill=cc)
    txt(200, 30, "Measure up to 85 programs per cell.")
    txt(200, 43, "Compare the same cell class")
    txt(200, 55, "across 22 diseases.")
    txt(373, 30, "Use HiMOAgent to retrieve")
    txt(373, 43, "the supporting studies and")
    txt(373, 55, "repeat a test without one study.")
    out.subset_fonts()
    out.save("Fig1.pdf", deflate=True, garbage=4)


if __name__ == "__main__":
    atlas()
