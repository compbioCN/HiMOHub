"""Replace panel E on the figure drawing Figure 1 master. Run after coverage/make.py."""

from pathlib import Path
import os, sys, pymupdf as fitz

original = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else None
os.chdir(Path(__file__).resolve().parent)
Path("work").mkdir(exist_ok=True)
doc = fitz.open(original if original else Path("../figure_drawing/Submission/Figures/Fig1.pdf"))
pg = doc[0]
r = fitz.Rect(0, 586.08, pg.rect.width, pg.rect.height)
pg.add_redact_annot(r, fill=(1, 1, 1))
pg.apply_redactions(images=2, graphics=1, text=0)
pg.show_pdf_page(r, fitz.open("coverage/E.pdf"), 0, keep_proportion=False)
doc.save("work/assembled1.pdf", garbage=4, deflate=True)
pg.get_pixmap(matrix=fitz.Matrix(1.3, 1.3)).save("work/new1.png")
