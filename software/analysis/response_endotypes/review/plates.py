from pathlib import Path
import string, json, shutil, io
from himofig import plt
import pymupdf as fitz
import pandas as pd

D = Path(__file__).resolve().parents[1]
v = D.parent / "cellular_landscape"
m = 72 / 25.4


def source(k):
    return (v if k in ("F1", "F2", "F3") else D) / "output" / k


def manifest(k):
    return json.loads((source(k) / (k + ".json")).read_text())


def plate(f, rows):
    dest = D / "output" / f
    results = []
    if isinstance(rows, str):
        d = manifest(rows)
        shutil.copytree(source(rows), dest, dirs_exist_ok=True)
        for j in dest.rglob(rows + "*"):
            if rows != f:
                j.rename(j.with_name(j.name.replace(rows, f)))
        return [[f, key, rows, key, title] for key, title in d["titles"].items()]
    dest.mkdir(exist_ok=True)
    (dest / "panels").mkdir(exist_ok=True)
    fig = fitz.open()
    page = fig.new_page(width=183 * m, height=sum(a[-1] for a in rows) * m)
    letters = iter(string.ascii_uppercase)
    Y = 0
    d = dict(width=183, height=sum(a[-1] for a in rows), boxes={}, titles={})
    for name, group, y0, h in rows:
        info = manifest(name)
        for l in group:
            lab = next(letters)
            x, y, width, height = info["boxes"][l]
            y = y - y0 + Y
            d["boxes"][lab] = [x, y, width, height]
            d["titles"][lab] = info["titles"][l]
            results.append([f, lab, name, l, info["titles"][l]])
            prev = source(name) / "panels" / (name + l + ".pdf")
            final = dest / "panels" / (f + lab + ".pdf")
            if l == lab:
                shutil.copyfile(prev, final)
            else:
                doc = fitz.open(prev)
                p = doc[0]
                word = next(
                    s
                    for b in p.get_text("dict")["blocks"]
                    for r in b.get("lines", [])
                    for s in r["spans"]
                    if s["size"] >= 13.9 and s["text"].strip() == l
                )
                r = fitz.Rect(word["bbox"])
                x0, yb = word["origin"]
                p.add_redact_annot(fitz.Rect(r.x0 + 1, r.y0 + 4, r.x1 - 1, r.y1 - 4), fill=False)
                p.apply_redactions(images=0, graphics=0)
                u = plt.figure(figsize=(width / 25.4, height / 25.4))
                u.text(
                    x0 / p.rect.width,
                    1 - yb / p.rect.height,
                    lab,
                    size=14,
                    weight="bold",
                    va="baseline",
                    ha="left",
                )
                bf = io.BytesIO()
                u.savefig(bf, format="pdf", transparent=True)
                plt.close(u)
                with fitz.open(stream=bf.getvalue(), filetype="pdf") as label:
                    p.show_pdf_page(p.rect, label, 0)
                doc.save(final, garbage=4, deflate=True)
                doc.close()
            with fitz.open(final) as j:
                page.show_pdf_page(fitz.Rect(x * m, y * m, (x + width) * m, (y + height) * m), j, 0)
        Y += h
    (dest / (f + ".json")).write_text(json.dumps(d, indent=2))
    fig.save(dest / (f + ".pdf"), garbage=4, deflate=True)
    page.get_pixmap(dpi=170).save(dest / (f + ".png"))
    fig.close()
    return results


plan = {
    "F1": "F1",
    "F2": "F2",
    "F3": [("S80", "AB", 0, 103), ("S80", "FGH", 164, 65), ("S81", "HI", 166, 60)],
    "F4": [("S84", "A", 0, 155), ("S85", "AB", 0, 80)],
    "F5": [("F3", "ABCDEF", 0, 126), ("S86", "GHI", 123, 112)],
    "F6": "S88",
    "F7": "S87",
    "F8": [("S82", "ABCDEFGHI", 0, 179), ("S89", "ABC", 0, 59)],
}
rows = []
for name, items in plan.items():
    rows += plate(name, items)
pd.DataFrame(rows, columns="figure panel origin original title".split()).to_csv(
    D / "release/Figure_map_28.tsv", sep="\t", index=False
)
for kind, names in [("main", list(plan)), ("focus", ["S" + str(i) for i in range(80, 91)])]:
    z = fitz.open()
    for name in names:
        with fitz.open(D / "output" / name / (name + ".pdf")) as j:
            z.insert_pdf(j)
    z.set_toc([[1, k, i + 1] for i, k in enumerate(names)])
    z.save(D / "release" / f"HiMOHub_{kind}28.pdf", garbage=4, deflate=True)
    z.close()
