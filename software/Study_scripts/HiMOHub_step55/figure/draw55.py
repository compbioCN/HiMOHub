"""Replace selected vector panels on earlier figure plates. Supply the bundled inputs and licensed Arial fonts."""

import os, sys, fitz, numpy as np, pandas as pd
from pathlib import Path

D = Path(__file__).resolve().parent
T = D / "inputs"
out = Path(sys.argv[1]) if len(sys.argv) > 1 else D / "output"
out.mkdir(exist_ok=True, parents=True)
fontdir = Path(os.environ["ARIAL_DIR"])
fonts = [fitz.Font(fontfile=str(fontdir / (name + ".TTF"))) for name in ["ARIAL", "ARIALBD"]]


def col(s):
    return tuple(k / 255 for k in bytes.fromhex(s))


b, r, g, v, black, white, rule = map(
    col, ["226FA7", "E85F46", "55AA99", "746AB6", "000000", "FFFFFF", "A6BBC5"]
)


def t(x, y, s, size=9, bold=False, al="l"):
    f = fonts[int(bold)]
    w = f.text_length(s, fontsize=size)
    x -= w * {"l": 0, "r": 1, "c": 0.5}[al]
    assert 0 <= x and x + w <= p.rect.width and y <= p.rect.height - 1, (s, x, y)
    txt.append((x, y), s, font=f, fontsize=size)


def line(x, y, u, w, c=black, lw=0.6, dash=None):
    p.draw_line((x, y), (u, w), color=c, width=lw, dashes=dash)


def dot(x, y, c, fill=True, rad=2.2):
    p.draw_circle((x, y), rad, color=c, fill=c if fill else white, width=0.7)


def ci(axis, y, mu, lo, hi, c, fill=True):
    a, x, h = map(axis, [lo, mu, hi])
    line(a, y, h, y, c, 1.15)
    line(a, y - 1.75, a, y + 1.75, c, 0.85)
    line(h, y - 1.75, h, y + 1.75, c, 0.85)
    dot(x, y, c, fill)


def ax(x, w, top, y, low, high, ticks, fmt=lambda x: str(x).replace("-", "−")):
    f = lambda n: x + (n - low) * w / (high - low)
    line(f(0), top, f(0), y, black, 0.55, "[1.5 1.5] 0")
    line(x, y, x + w, y)
    for z in ticks:
        xx = f(z)
        line(xx, y, xx, y + 2.5)
        t(xx, y + 12, fmt(z), al="c")
    return f


def start(n, rect):
    global doc, p, txt
    doc = fitz.open(T / f"Fig{n}.pdf")
    p = doc[0]
    p.add_redact_annot(fitz.Rect(*rect), fill=white)
    p.apply_redactions(images=0, graphics=1, text=0)
    txt = fitz.TextWriter(p.rect)


def finish(n):
    txt.write_text(p, color=black)
    doc.subset_fonts()
    doc.save(out / f"Fig{n}.pdf", deflate=True, garbage=4)
    doc.close()


def table(fn):
    return pd.read_table(T / (fn + ".tsv"))


def four():
    start(4, (243, 290, 516, 488))
    t(248, 307, "E", 14, True)
    t(383, 307, "Intensity minus bias", 10, True, "c")
    a = table("overall")
    x = table("replication")
    f = ax(345, 128, 323, 447, -0.16, 0.22, [-0.1, 0, 0.1, 0.2])
    t(339, 327, "Held out (13)", 9, True, "r")
    t(495, 327, "P", 9, True, "c")
    for (i, label), y in zip(
        [(0, "Observed"), (4, "Count correction"), (2, "Similar reliability"), (1, "Matched")],
        [340, 355, 370, 385],
    ):
        k = a.iloc[i]
        t(339, y + 3, label, al="r")
        ci(f, y, k.gap, k.t_low, k.t_high, g if i == 1 else b)
        t(495, y + 3, "%.4f" % k.exact_p if k.exact_p < 0.01 else "%.3f" % k.exact_p, al="c")
    line(254, 394, 512, 394, rule, 0.55)
    t(339, 406, "Additional (4)", 9, True, "r")
    for row, y, c, z in zip(x.itertuples(), [418, 434], [b, g], ["Observed", "Matched"]):
        t(339, y + 3, z, al="r")
        ci(f, y, row.delta, row.lo, row.hi, c)
        t(495, y + 3, "%.3f" % row.p_exact, al="c")
    t(407, 476, "Difference in mean r", 10, False, "c")
    finish(4)


def seven():
    start(7, (0, 578, 519, 695))
    d = table("study_summary")
    for i, (gene, off, label) in enumerate(
        [("S100A8+A9", 0, "S100A8/A9 share"), ("IL32", 172, "IL32 share")]
    ):
        t(3 + off, 592, chr(71 + i), 14, True)
        t(92 + off, 592, label, 10, True, "c")
        f = ax(off + 65, 96, 598, 664, -3, 3.5, [-2, 0, 2, 3], lambda z: str(2**z))
        line(off + 5, 630, off + 165, 630, rule)
        for k, (study, nm) in enumerate(
            [
                ("GSE314158", "Skin"),
                ("GSE283625", "UC"),
                ("GSE234713", "Colon"),
                ("GSE206391", "Skin I"),
                ("GSE202011", "Skin II"),
                ("GSE283945", "CD"),
            ]
        ):
            u = d[d.study.eq(study) & d.gene.eq(gene)].iloc[0]
            y = 602 + k * 10 + (2 if k >= 3 else 0)
            t(60 + off, y + 3, nm + " (" + str(int(u.n)) + ")", al="r")
            ci(f, y, u["mean"], u.lo, u.hi, r if nm.startswith("Skin") else b, k < 3)

        t(85 + off, 689, "Epithelial / immune OR", 9.5, al="c")
    t(349, 592, "I", 14, True)
    t(441, 592, "IL32 in the atlas", 10, True, "c")
    f = ax(397, 114, 600, 664, -10, 1, [-9, -6, -3, 0])
    for j, (name, c, lab) in enumerate([("Skin", r, "Skin (6)"), ("Intestine", b, "Gut (7)")]):
        a = table("atlas_studies")
        u = a[a.organ.eq(name)].delta_median.sort_values()
        y = 615 + 31 * j
        t(392, y + 3, lab, al="r")
        for i, val in enumerate(u):
            dot(f(val), y + [0, -6, 6, -1, 5, -5, 0][i], c, rad=2.35)
    t(433, 689, "Epithelium − T cells (log CPM)", 9, al="c")
    finish(7)


def eight():
    start(8, (0, 328, 255, 641))
    t(3, 347, "E", 14, True)
    t(135, 347, "IFN and ICAM1 across sites and visits", 10, True, "c")
    a = table("site")
    f = ax(85, 158, 354, 449, -0.36, 0.82, [-0.3, 0, 0.3, 0.6])
    for k, ((name, m), label) in enumerate(
        zip(a.groupby("study", sort=False), ["IBDome", "MSCCR", "CD", "Week 6", "Week 22"])
    ):
        y = 363 + 18 * k
        t(80, y + 3, label + f" ({int(m.n.iloc[0])})", al="r")
        for typ, c, h in [("intensity", b, -3), ("bias", r, 3)]:
            u = m[m.term == typ].iloc[0]
            ci(f, y + h, u.rho, u.low, u.high, c, u.q < 0.05)
    t(161, 475, "Spearman ρ", 10, al="c")
    line(4, 485, 251, 485, rule)
    t(3, 501, "G", 14, True)
    t(135, 501, "IFN and early response in tissue", 10, True, "c")
    z = table("outside")
    low = np.floor(min(-0.1, z.low.min()) * 2) / 2
    high = np.ceil(max(0.1, z.high.max()) * 2) / 2
    f = ax(
        101,
        139,
        508,
        585,
        low,
        high,
        np.arange(np.ceil(low), high, 0.75) if high < 2 else np.arange(-1, 2.1, 1),
    )
    groups = [m for _, m in z.groupby("series", sort=False)] + [table("extent")]
    for j, (m, label) in enumerate(
        zip(groups, ["Patch grade", "Scalp lesion", "Eosinophils", "Active EoE", "Scalp extent"])
    ):
        y = 515 + j * 14.8
        t(95, y + 3, label + f" ({int(m.n.iloc[0])})", al="r")
        for typ, c, h in [("intensity", b, -3), ("bias", r, 3)]:
            u = m[m.term == typ].iloc[0]
            ci(f, y + h, u.beta, u.low, u.high, c, u.q < 0.05)
    t(170, 610, "Standardized slope", 10, al="c")
    for x, c, k in [
        (8, b, "Intensity"),
        (63, r, "Bias"),
        (111, black, "q < 0.05"),
        (171, black, "q ≥ 0.05"),
    ]:
        dot(x, 626, c, x < 170)
        t(x + 7, 629, k)
    finish(8)


four()
seven()
if (T / "outside.tsv").exists():
    eight()
