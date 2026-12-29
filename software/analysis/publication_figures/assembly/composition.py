"""Combine the epithelial reconstruction and IL1R2 comparisons."""

import os
from pathlib import Path

import pymupdf as pdf

source = Path(os.environ["HIMO_ORIGINAL"]) / "Submission/Figures"
bold = str(Path(os.environ["ARIAL_DIR"]) / "ARIALBD.TTF")
base = pdf.open(source / "Fig5.pdf")
myeloid = pdf.open(source / "Fig6.pdf")
part = myeloid[0]
for rect in [
    (346, 21, 462, 34),
    (354, 434, 434, 446),
    (393, 575, 472, 587),
    (262, 12, 275, 29),
    (262, 423, 275, 440),
    (0, 0, 259, 643),
    (259, 218, 518.74, 419),
]:
    part.add_redact_annot(pdf.Rect(rect), fill=False)
part.apply_redactions(images=0, graphics=0, text=0)
doc = pdf.open()
page = doc.new_page(width=519.5, height=730)
page.show_pdf_page(base[0].rect + (1.17, 0, 1.17, 0), base, 0, keep_proportion=False)
page.insert_font(fontname="arbd", fontfile=bold)
regular = str(Path(os.environ["ARIAL_DIR"]) / "ARIAL.TTF")
page.insert_font(fontname="arreg", fontfile=regular)


def place(x, y, text, boldface=False):
    fs = 10 if boldface else 9
    width = pdf.Font(fontfile=(bold if boldface else regular)).text_length(
        text, fontsize=fs
    )
    page.insert_text(
        (x - width / 2, y),
        text,
        fontsize=fs,
        fontname="arbd" if boldface else "arreg",
        color=(0, 0, 0),
    )


for label, x, top in [("H", 0, 12), ("I", 259.74, 416.096)]:
    clip = pdf.Rect(259, top, 518.74, top + 210)
    page.show_pdf_page(
        pdf.Rect(x, 518, x + 259.74, 728), myeloid, 0, clip=clip, keep_proportion=False
    )
    page.insert_text(
        (x + 4.00, 531.095), label, fontname="arbd", fontsize=14, color=(0, 0, 0)
    )
place(134, 530.1, "IL1R2 program across tissues", True)
place(395, 530.1, "IL1R2 program in 35 paired donors", True)
place(192, 562, "Reversal q = 0.0013")
place(447, 561, "Targeted q = 0.043")
place(447, 573, "Full screen q = 0.373")
doc.subset_fonts()
doc.save("Fig4.pdf", deflate=True, garbage=4)
