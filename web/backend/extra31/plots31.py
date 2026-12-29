"""Vector PDF reference sheets of gene-set enrichment and cell interactions."""
import os
from service_ex31 import *
import sys, time, traceback, fitz

from reportlab.pdfgen.canvas import Canvas
from reportlab.pdfbase import pdfmetrics as fm
from reportlab.pdfbase.ttfonts import TTFont
from multiprocessing import get_context
from functools import lru_cache
import math

for k, fn in [("Arial", "ARIAL.TTF"), ("ArialBold", "ARIALBD.TTF")]:
    fm.registerFont(TTFont(k, os.path.join(os.environ["HIMOHUB_ARIAL_DIR"], "") + fn))


@lru_cache(maxsize=200000)
def trim(s, width):
    t = s.replace("_", " ")
    if fm.stringWidth(t, "Arial", 9) <= width:
        return t
    a, b = 2, len(t)
    while a < b:
        n = (a + b + 1) // 2
        if fm.stringWidth(t[:n] + "...", "Arial", 9) > width:
            b = n - 1
        else:
            a = n
    return t[:a] + "..."


def colour(v, peak, blue):
    if not np.isfinite(v):
        return (0.88, 0.89, 0.9)
    t = min(1.0, abs(v) / (peak or 1))
    c = [0.10, 0.36, 0.66] if blue or v < 0 else [0.78, 0.2, 0.12]
    return tuple(0.99 * (1 - t) + t * j for j in c)


def sheet(doc, title, caption, legend, labels, rows, arr, peak, blue=False):
    h, w = arr.shape
    label_space = min(
        367,
        max(
            105,
            math.ceil(max(fm.stringWidth(term.replace("_", " "), "Arial", 9) for term in rows))
            + 42,
        ),
    )
    dx = min(38, (794 - label_space) / w)
    x0 = round((794 + label_space - dx * w) / 2)
    y0 = 444
    doc.setFillColorRGB(0, 0, 0)
    doc.setFont("ArialBold", 15)
    doc.drawString(29, 627, title)
    doc.setFont("Arial", 10)
    doc.drawRightString(812, 627, caption)
    doc.setStrokeColorRGB(0.15, 0.38, 0.61)
    doc.setLineWidth(0.75)
    doc.line(29, 615, 812, 615)
    doc.setFont("Arial", 9)
    for i, lab in enumerate(labels):
        doc.saveState()
        doc.translate(x0 + (i + 0.58) * dx, y0 + 9)
        doc.rotate(76)
        doc.drawString(0, 0, trim(lab, 149))
        doc.restoreState()
    for j, r in enumerate(rows):
        y = y0 - (j + 1) * 20
        doc.setFillColorRGB(0, 0, 0)
        doc.drawRightString(x0 - 7, y + 7, trim(r, x0 - 34))
        for a, v in enumerate(arr[j]):
            doc.setFillColorRGB(*colour(float(v), peak, blue))
            doc.rect(x0 + a * dx, y, dx - 0.55, 19.45, stroke=0, fill=1)
    x = 321
    doc.setFont("ArialBold", 10)
    doc.setFillColorRGB(0, 0, 0)
    doc.drawRightString(x - 12, 36, legend)
    for j in range(100):
        d = j / 99 if blue else j / 99 * 2 - 1
        doc.setFillColorRGB(*colour(d, 1, blue))
        doc.rect(x + j * 2, 35, 2.05, 10, stroke=0, fill=1)
    doc.setFillColorRGB(0, 0, 0)
    doc.setFont("Arial", 9)
    text = str(int(peak)) if blue else f"{peak:.2f}"
    clipped = legend == "Mean target z" and peak > 2.49
    doc.drawCentredString(x, 21, "0" if blue else ("≤" if clipped else "") + "-" + text)
    doc.drawCentredString(x + 200, 21, ("≥" if clipped else "") + text)
    if not blue:
        doc.drawCentredString(x + 100, 21, "0")
        doc.setFillColorRGB(0.88, 0.89, 0.90)
        doc.rect(x + 244, 35, 10, 10, stroke=0, fill=1)
        doc.setFillColorRGB(0, 0, 0)
        doc.drawString(x + 261, 35, "Unavailable")
    doc.showPage()


def build(i):
    t = time.time()
    f = D / str(i)
    o = f / "networks.pdf"
    if o.exists() and "--force" not in sys.argv:
        return i, "skip"
    temp = o.with_suffix(".tmp")
    doc = Canvas(str(temp), pagesize=(842, 654), pageCompression=1)
    project = old.study(i)
    caption = project["project"] + "  /  " + format(project["n"], ",") + " profiles"
    doc.setTitle("HiMOHub  /  " + project["project"])
    doc.setAuthor("HiMOHub")
    entries = []
    for k, title in [
        ("lineage", "Cell types"),
        ("subtype", "Cell subtypes"),
        ("local", "Leiden clusters"),
    ]:
        meta = project["levels"][k]
        labels = meta["labels"]
        rankids = meta["groups"]
        ma = array(i, k)

        def render(family, metric, groups, terms, scores, signal=False):
            if len(groups) == 0 or len(terms) == 0 or not np.any(np.isfinite(scores)):
                return
            chapter = title + "   /   " + family
            start = doc.getPageNumber()
            doc.bookmarkPage("p" + str(start))
            doc.addOutlineEntry(chapter, "p" + str(start), level=0)
            if signal:
                chosen = np.arange(len(terms))
            else:
                ok = np.where(np.isfinite(scores), scores, 0)
                extrema = np.abs(ok).max(axis=1)
                keep = np.isfinite(scores).any(axis=1)
                high = np.abs(ok).argmax(axis=0)
                candidates = [z for z in dict.fromkeys(high.tolist()) if keep[z]]
                candidates = sorted(candidates, key=lambda z: -extrema[z])
                chosen = list(
                    dict.fromkeys(
                        candidates + [z for z in np.argsort(-extrema, kind="stable") if keep[z]]
                    )
                )[:18]
                chosen = sorted(
                    chosen, key=lambda z: (np.argmax(abs(ok[z])), -ok[z, np.argmax(abs(ok[z]))])
                )
            peak = float(np.nanmax(np.abs(scores[chosen, :]))) or 1.0
            if metric == "Mean target z":
                peak = min(peak, 2.5)
            for a in range(0, len(chosen), 18):
                ix = chosen[a : a + 18]
                for b in range(0, len(groups), 20):
                    labs = groups[b : b + 20]
                    section = f"{b + 1}–{b + len(labs)} of {len(groups)}"
                    if signal:
                        section = f"Senders {a + 1}–{a + len(ix)}   Receivers " + section
                    sheet(
                        doc,
                        chapter,
                        caption + "   /   " + section,
                        metric,
                        [labels[g] for g in labs],
                        [terms[j] for j in ix],
                        scores[ix, b : b + len(labs)],
                        peak,
                        signal,
                    )
            entries.append([k, family, start, doc.getPageNumber() - 1])

        factors0 = info(i)["factors"]
        idx = np.where(np.asarray(meta["n"]) >= 5)[0]
        render(
            "TF activity",
            "Mean target z",
            idx,
            [factors()[j][0] for j, *_ in factors0],
            small(i, "means")[k][:, idx],
        )
        b = array(i, "cci_" + k)
        grp = b["keep"].tolist()
        render("CellChatDB", "Expressed pairs", grp, [labels[v] for v in grp], b["count"], True)
        if not rankids:
            continue
        r = old.ranked(i, k)[0]
        n = (r >= 0).sum(axis=1)[:, None]
        full = np.stack([old.gsfield(i, k, j) for j in rankids])
        x = full["k"]
        z = np.sqrt(x * (1 - x / n).clip(min=0))
        with np.errstate(divide="ignore", invalid="ignore"):
            nes = full["es"] * (z + 0.12 + 0.11 / z) / (np.sqrt(np.pi / 2) * np.log(2))
        for family, (l, h) in old.book()["ranges"].items():
            render(family, "NES", rankids, [t[0] for t in old.book()["terms"][l:h]], nes[:, l:h].T)
        for family, (l, h) in sets()["spans"].items():
            nt = family in ("ChEA", "ENCODE", "DoRothEA")
            v = ma["z"][:, l:h].T if nt else ma["z"][:, l:h].T / (np.sqrt(np.pi / 2) * np.log(2))
            render(
                family, "Rank z" if nt else "NES", rankids, [t[0] for t in sets()["terms"][l:h]], v
            )
    doc.save()
    with fitz.open(temp, filetype="pdf") as verify:
        assert len(verify) == entries[-1][-1]
        for page in verify:
            fonts = {
                span["font"]
                for block in page.get_text("dict")["blocks"]
                for ln in block.get("lines", [])
                for span in ln["spans"]
            }
            assert len(fonts) == 2 and all("Arial" in name for name in fonts), fonts
    temp.replace(o)
    (f / "sheets.json").write_text(json.dumps(entries))
    return i, len(entries), entries[-1][-1], round(time.time() - t, 2)


def task(i):
    try:
        return build(i)
    except Exception:
        return i, "ERROR", traceback.format_exc()


if __name__ == "__main__":
    os.umask(0o077)
    sets()
    factors()
    old.book()
    with get_context("fork").Pool(14) as pool:
        for row in pool.imap_unordered(task, range(260)):
            print(*row, flush=True)
