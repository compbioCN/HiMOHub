"""Combine cell expression and synovial chromatin measurements for Figure 3."""

import os
from pathlib import Path
from statistics import mean

import openpyxl as xl
import pymupdf as pdf

OUT = Path.cwd()
BASE = Path(os.environ["HIMO_ORIGINAL"])
SOURCES = Path(os.environ["HIMO_SOURCE"])
TITLE = "Figure 3 | The S100 program shows a stronger myeloid preference than the interferon program in both controls and cases"
FONT_DIR = Path(os.environ["ARIAL_DIR"])
FONT_PATHS = [FONT_DIR / "ARIAL.TTF", FONT_DIR / "ARIALBD.TTF"]
FONTS = [pdf.Font(fontfile=str(name)) for name in FONT_PATHS]
assert [f.name for f in FONTS] == ["Arial Regular", "Arial Bold"]
BLACK = (0, 0, 0)
WHITE = (1, 1, 1)
IFN = (114 / 255, 107 / 255, 174 / 255)
S100 = (224 / 255, 95 / 255, 72 / 255)
COLORS = {"IFN": IFN, "S100": S100, "Both": BLACK}
START = {"PF004": "IFN", "PF011": "S100"}


def chromatin():
    wb = xl.load_workbook(SOURCES / "EDFig5.xlsx", read_only=True, data_only=True)
    coverage = [
        r
        for r in wb["ATAC coverage"].values
        if r[0] in ("scATAC_243917_myeloid", "scATAC_243917_Tcell") and r[2] in START
    ]
    assert len(coverage) == 4 and all(r[7] == 541 for r in coverage)
    panels = {START[r[2]]: set(r[6].split("|")) for r in coverage}
    assert all(set(r[6].split("|")) == panels[START[r[2]]] for r in coverage)
    assert len(panels["IFN"]) == 21 and len(panels["S100"]) == 20
    assert panels["S100"] & panels["IFN"] == {"ANKRD22"}
    genes = panels["IFN"] | panels["S100"]
    per_gene = []
    for r in wb["Gene evidence"].values:
        if r[0] not in genes:
            continue
        label = (
            "Both" if r[0] == "ANKRD22" else "S100" if r[0] in panels["S100"] else "IFN"
        )
        per_gene.append((r[0], label, r[11], r[10], r[12]))
        assert abs(r[10] - r[11] - r[12]) < 1e-6
    assert len(per_gene) == len(genes) == len(set(r[0] for r in per_gene))
    paired = list(wb["A paired scores"].values)
    diffs = [r for r in wb["B paired differences"].values if r[1] == "Tcell"]
    tests = list(wb["B statistics"].values)
    a_stats = list(wb["A statistics"].values)
    wb.close()
    assert len(diffs) == len(set(r[0] for r in diffs)) == 10 and len(tests) == 7
    for donor, comp, intf, s100, diff in diffs:
        assert abs(s100 - intf - diff) < 1e-6
        bycell = {r[1]: r[2:] for r in paired if r[0] == donor}
        for k, val in enumerate((intf, s100)):
            assert (
                abs(
                    bycell["scATAC_243917_myeloid"][k]
                    - bycell["scATAC_243917_Tcell"][k]
                    - val
                )
                < 1e-6
            )
    for k, (pf, program) in enumerate(START.items()):
        average = mean(r[4] for r in per_gene if r[0] in panels[program])
        assert abs(average - mean(r[2 + k] for r in diffs)) < 1e-6
        assert (
            abs(average - next(r[3] for r in a_stats if r[0] == "Tcell" and r[1] == pf))
            < 1e-6
        )
    assert (
        abs(mean(r[4] for r in diffs) - tests[1][3]) < 1e-6
        and tests[1][8] == 0.00390625
    )
    return per_gene, paired, diffs, tests, a_stats


def render(gene_data, donor_data):
    doc = pdf.open(BASE / "Submission" / "Figures" / "Fig3.pdf")
    p = doc[0]
    # Remove the old bulk panels from the page stream, including all text.
    p.add_redact_annot((0, 411, p.rect.width, p.rect.height), fill=False)
    for x1, x2 in [(16, 95), (184, 275), (332, 460)]:
        p.add_redact_annot((x1, 284, x2, 293), fill=False)
    p.apply_redactions(graphics=1)
    p.set_cropbox((0, 0, p.rect.width, 641))
    for i, file in enumerate(FONT_PATHS):
        p.insert_font(fontname="Arial" + str(i), fontfile=str(file))

    def txt(x, y, t, sz=9, bold=False, anchor="left", vertical=False):
        font = FONTS[int(bold)]
        dx = {"left": 0, "center": 0.5, "right": 1}[anchor] * font.text_length(
            t, fontsize=sz
        )
        p.insert_text(
            (x, y + dx) if vertical else (x - dx, y),
            t,
            fontsize=sz,
            fontname="Arial" + str(int(bold)),
            color=BLACK,
            rotate=90 if vertical else 0,
        )

    def line(a, b, c=BLACK, w=0.6, dash=None):
        p.draw_line(a, b, color=c, width=w, dashes=dash)

    def dot(x, y, co, rad=2.15):
        p.draw_circle((x, y), rad, color=WHITE, width=0.45, fill=co)

    txt(20.4, 291.98, "Myeloid share of expression", 10, True)
    txt(187.65, 291.98, "S100 − IFN difference", 10, True)
    txt(332.22, 291.98, "Expression in cases vs controls", 10, True)
    txt(2.835, 428.25, "F", 14, True)
    txt(20.4, 427.3, "Promoter accessibility in RA synovium", 10, True)
    txt(270, 428.25, "G", 14, True)
    txt(287.6, 427.3, "Difference in accessibility within donors", 10, True)
    top, base = 439, 607
    left, right = 39, 207
    cx = lambda val: left + val * (right - left) / 100
    cy = lambda val: base - val * (base - top) / 100
    line((left, top), (left, base))
    line((left, base), (right, base))
    line((left, base), (right, top), (0.21, 0.24, 0.25), 0.55, "[2 2] 0")
    for v in range(0, 101, 20):
        line((cx(v), base), (cx(v), base + 2))
        line((left - 2, cy(v)), (left, cy(v)))
        txt(cx(v), base + 12, str(v), anchor="center")
        txt(left - 4, cy(v) + 3, str(v), anchor="right")
    txt(
        12,
        (base + top) / 2,
        "Myeloid cells (percentile)",
        10,
        anchor="center",
        vertical=True,
    )
    txt((left + right) / 2, base + 26, "T cells (percentile)", 10, anchor="center")
    for j, (program, color) in enumerate(COLORS.items()):
        y = 454 + 15 * j
        dot(222, y, color, 2.5)
        txt(229, y + 3, program)
    for gene, prog, x, y, dif in gene_data:
        dot(cx(x), cy(y), COLORS[prog], 2.25)
    callouts = {
        "S100A8": (43, 535, "left"),
        "S100A9": (88, 511, "left"),
        "OAS1": (109, 454, "center"),
        "IFITM1": (165, 583, "left"),
    }
    for gene, prog, x, y, dif in gene_data:
        if gene in callouts:
            labx, laby, al = callouts[gene]
            tx, ty = cx(x), cy(y)
            ex, ey = {
                "S100A8": (47, 537),
                "S100A9": (86, 509),
                "OAS1": (115, 457),
                "IFITM1": (164, 578),
            }[gene]
            fraction = 3.1 / ((tx - ex) ** 2 + (ty - ey) ** 2) ** 0.5
            line(
                (tx + fraction * (ex - tx), ty + fraction * (ey - ty)), (ex, ey), w=0.5
            )
            txt(labx, laby, gene, anchor=al)
    left, right = 316, 505
    gy = lambda v: base - (v + 10) * (base - top) / 50
    line((left, top), (left, base))
    line((left, base), (right, base))
    line((left, gy(0)), (right, gy(0)), (0.21, 0.24, 0.25), 0.55, "[2 2] 0")
    for v in range(-10, 41, 10):
        line((left - 2, gy(v)), (left, gy(v)))
        txt(left - 4, gy(v) + 3, str(v).replace("-", "−"), anchor="right")
    txt(
        281,
        (base + top) / 2,
        "Myeloid − T cells (percentile points)",
        10,
        anchor="center",
        vertical=True,
    )
    ax, bx = 352, 469
    for xx, prog in [(ax, "IFN"), (bx, "S100")]:
        line((xx, base), (xx, base + 2))
        txt(xx, base + 14, prog, 10, anchor="center")

    # Separate close measurements horizontally without changing the ordinate.
    def positions(column):
        out = {}
        for r in sorted(donor_data, key=lambda r: r[column]):
            y = gy(r[column])
            for x in (0, -5, 5, -10, 10):
                if all((x - j) ** 2 + (y - k) ** 2 >= 4.9**2 for j, k in out.values()):
                    out[r[0]] = (x, y)
                    break
        return out

    xs, ys = positions(2), positions(3)
    pts = []
    for r in donor_data:
        x0, y0 = xs[r[0]]
        x1, y1 = ys[r[0]]
        line((ax + x0, y0), (bx + x1, y1), (0.48, 0.55, 0.62), 0.65)
        pts.extend(((ax + x0, y0, IFN), (bx + x1, y1, S100)))
    for x, y, col in pts:
        dot(x, y, col, 2.65)
    txt(327, 451, "q = 0.0039", 9)
    doc.set_metadata(
        {"title": TITLE, "subject": "Human inflammation across cell lineages"}
    )
    doc.subset_fonts()
    doc.save(OUT / "Fig3.pdf", garbage=4, deflate=True, clean=True)
    doc.close()
    doc = pdf.open(OUT / "Fig3.pdf")
    p = doc[0]
    assert "Bulk expression" not in p.get_text()
    assert all("Arial" in f[3] for f in p.get_fonts(full=True))
    spans = [
        s
        for b in p.get_text("dict")["blocks"]
        for l in b.get("lines", [])
        for s in l["spans"]
    ]
    assert min(s["size"] for s in spans) >= 8.99 and all(s["color"] == 0 for s in spans)

    doc.close()


if __name__ == "__main__":
    gene, paired, donor, stats, single = chromatin()
    render(gene, donor)
