"""Make a figure booklet with one vector figure and its legend per page."""

from pathlib import Path
import os, sys, re, json, argparse
import pymupdf as fitz

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("figures", type=Path, help="Directory of single-page PDF masters.")
parser.add_argument(
    "legends", type=Path, help="JSON object mapping each figure key to [title, body]."
)
parser.add_argument("output", type=Path)
args = parser.parse_args()
source = json.loads(args.legends.read_text(encoding="utf-8"))
names = {}
L = {}
for key, (title, body) in source.items():
    match = re.fullmatch(r"(Fig|EDFig|SupFig)([1-9][0-9]*)", key)
    if not match:
        raise ValueError(key)
    names[key] = {
        "Fig": "Figure ",
        "EDFig": "Extended Data Fig. ",
        "SupFig": "Supplementary Fig. ",
    }[match[1]] + match[2]
    L[key] = {
        "title": title,
        "body": re.sub(r"(?<!\*)\*([A-Z,–]+)\*(?!\*)", r"**\1**", body).replace("_", ""),
    }


def figpath(key):
    return args.figures / f"{key}.pdf"


font = {
    k: fitz.Font(fontfile=os.environ["ARIAL_DIR"] + "/" + nam + ".TTF")
    for k, nam in zip("rbi", ("ARIAL", "ARIALBD", "ARIALI"))
}
supermap = str.maketrans("⁰¹²³⁴⁵⁶⁷⁸⁹⁺⁻₀₁₂", "0123456789+−012")
expr = re.compile(
    r"(\*\*.*?\*\*|[⁰¹²³⁴⁵⁶⁷⁸⁹⁺⁻]+|[₁₂₀]+|(?<![\w-])[Pqnrρt](?=\s*[<=>≥≤]|\stests?\b)|\b(?:S100A8/A9|S100A8|S100A9|S100A12|KCNJ15|LAMP3|LGALS2|IL32|ANKRD22|UTY|CXCL10|XIST|TSIX)\b)"
)


def lines(text, w, size):
    protein = any(word in text for word in ("serum", "protein", "proteom"))

    def splitbits(word):
        for s in expr.split(word):
            if not s:
                continue
            special = re.fullmatch("[⁰¹²³⁴⁵⁶⁷⁸⁹⁺⁻]+", s)
            sub = re.fullmatch("[₁₂₀]+", s)
            sc = 0.70 if sub or special else 1
            off = (0.21 if sub else -0.37 if special else 0) * size
            st = (
                "b"
                if s.startswith("**")
                else "i"
                if expr.fullmatch(s) and not special and not sub
                else "r"
            )
            if st == "b":
                s = s[2:-2]
            s = s.translate(supermap)
            yield s, st, sc * size, off, font[st].text_length(s, fontsize=sc * size)

    x = 0
    ln = []
    ls = []
    space = font["r"].text_length(" ", fontsize=size)
    for word in text.split():
        t = list(splitbits(word))
        wd = sum(a[-1] for a in t)
        if wd + x > w and ln:
            ls.append(ln)
            ln = []
            x = 0
        for s, k, sz, off, dx in t:
            ln.append((x, s, k, sz, off))
            x += dx
        x += space
    if ln:
        ls.append(ln)
    return ls


def draw(plates, f):
    p = fitz.open(figpath(f))
    w = 595.3
    h = p[0].rect.height
    wd = p[0].rect.width
    x = (w - wd) / 2
    ti = names[f] + " | " + L[f]["title"]
    size = 10.5
    tl = []
    s = ""
    for t in ti.split():
        st = (s + " " + t).strip()
        if font["b"].text_length(st, fontsize=11) > wd:
            tl.append(s)
            s = t
        else:
            s = st
    tl.append(s)
    ls = lines(L[f]["body"], wd, size)
    height = max(841.9, 24 + h + 18 + 14 * len(tl) + 6 + 13.35 * len(ls) + 25)
    pg = plates.new_page(width=w, height=height)
    pg.show_pdf_page(fitz.Rect(x, 24, x + wd, 24 + h), p, 0)
    tw = fitz.TextWriter(pg.rect)
    y = h + 24 + 20
    for t in tl:
        tw.append((x, y), t, font=font["b"], fontsize=11)
        y += 14
    y += 3
    for line in ls:
        for dx, s, k, sz, off in line:
            tw.append((x + dx, y + off), s, font=font[k], fontsize=sz)
        y += 13.35
    assert y < height - 8, (f, height, y)
    tw.write_text(pg, color=(0, 0, 0))
    return [len(ls), size, round(height)]


with fitz.open() as booklet:
    toc = []
    for key in source:
        draw(booklet, key)
        toc.append([1, names[key] + " | " + L[key]["title"], len(booklet)])
    booklet.set_toc(toc)
    booklet.save(args.output, garbage=4, deflate=True)
