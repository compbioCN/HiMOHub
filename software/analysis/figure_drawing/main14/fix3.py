from pathlib import Path
import sys, fitz, json

w = Path(__file__).resolve().parent
b = w.parents[1] / "response_endotypes"
sys.path.insert(0, str(b))
from modules28.plots import Page, tab, dot, BLUE, RED, top, Bbox

p = Page("F3G", 60)
a = p.panel("G", [0, 0, 83, 60], "FOXP3+ / VCAN+ IFN contrast", (26, 14, 14, 13))
z = tab("comparison")
a.axvline(0, c="k", ls=":", lw=0.6)
for j, k in enumerate(["other_T", "other_myeloid", "other_both"]):
    for u, (tag, col) in enumerate([("Discovery", BLUE), ("Held out", RED)]):
        y = z[(z.fold == tag) & (z.comparison == k)].iloc[0]
        dot(a, y.delta, y.lo, y.hi, j + 0.30 * (u - 0.5), col, 4, y.q < 0.05)
    a.text(1.04, j, f"{y.q:.3f}", transform=a.get_yaxis_transform(), va="center")
a.text(1.14, 1.02, "q", transform=a.transAxes)
a.set(
    yticks=range(3),
    yticklabels=["Other T cells", "Other myeloid", "Both other"],
    xlim=(-0.26, 0.49),
    xticks=[-0.2, 0, 0.2, 0.4],
    ylim=(2.55, -0.55),
    xlabel="Difference in r",
)
assert z.lo.min() > a.get_xlim()[0] and z.hi.max() < a.get_xlim()[1]
a.tick_params(axis="y", length=0)
a.spines.left.set_visible(False)
top(a, ["Discovery", "Held out"], [BLUE, RED], 1.035)
(w / "panels").mkdir(exist_ok=True)
p.fig.savefig(
    w / "panels/F3G.pdf", dpi=600, bbox_inches=Bbox.from_bounds(0, 0, 83 / 25.4, 60 / 25.4)
)
f = b / "output/F3"
spec = json.loads((f / "F3.json").read_text())
out = fitz.open()
k = 72 / 25.4
page = out.new_page(width=spec["width"] * k, height=spec["height"] * k)
for lab, (x, y, width, height) in spec["boxes"].items():
    with fitz.open((w if lab == "G" else f) / ("panels/F3" + lab + ".pdf")) as doc:
        page.show_pdf_page(fitz.Rect(x * k, y * k, (x + width) * k, (y + height) * k), doc, 0)
out.save(w / "Fig3.pdf", garbage=4, deflate=True)
with fitz.open(w / "Fig3.pdf") as doc:
    page = doc[0]
    fonts = set(
        (s["font"], round(s["size"], 1))
        for blk in page.get_text("dict")["blocks"]
        for line in blk.get("lines", [])
        for s in line["spans"]
    )
    print(fonts)
    assert all("Arial" in v[0] for v in fonts)
    page.get_pixmap(matrix=fitz.Matrix(1.8, 1.8)).save(w / "Fig3.png")
