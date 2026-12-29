"""Audit HiMOHub Page composites and independent panels without editing them.

  source program_families/env.sh
  python3 -B program_families/qa_pdf.py F6 S9      # named figures
  python3 -B program_families/qa_pdf.py            # available manifests
  python3 -B program_families/qa_pdf.py --all      # all 20 required

The per-glyph collision test is a review aid. It compares ink bounding boxes,
not glyph paths, graphic symbols or axis marks, so some warnings are benign.
"""

import argparse, csv, json, math, re, string, sys
from pathlib import Path
from collections import defaultdict, Counter
from io import BytesIO
import pymupdf as pdf
import numpy as np
from fontTools.ttLib import TTFont

D = Path(__file__).resolve().parent
MM = 72 / 25.4
names = (
    ["F" + str(i) for i in range(1, 11)]
    + ["S" + str(i) for i in range(1, 15)]
    + ["P" + str(i) for i in range(0, 18)]
)


def table(path, cols, rows):
    with path.open("w", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(cols)
        w.writerows(rows)


def scan(path, box, letter, level):
    issues = []
    im = []

    def add(status, code, msg):
        issues.append([path.stem, status, code, msg])

    if not path.is_file():
        add("ERROR", "missing", "No PDF")
        return [], issues, None, im
    chars = []
    faces = {}
    sizes = set()
    fonts = set()
    number = []
    with pdf.open(path) as doc:
        if len(doc) != 1:
            add("ERROR", "page_count", str(len(doc)))
        p = doc[0]
        w, h = p.rect.width, p.rect.height
        if max(abs(w - box[2]), abs(h - box[3])) > 0.10:
            add("ERROR", "size", f"{w:.2f} x {h:.2f} pt, expected {box[2]:.2f} x {box[3]:.2f}")
        for ref, fmt, typ, full, *_ in p.get_fonts():
            key = full.split("+")[-1]
            try:
                buf = doc.extract_font(ref)[3]
                if not buf:
                    raise ValueError("no embedded data")
                ttf = TTFont(BytesIO(buf))
                faces[key] = ttf
            except Exception as err:
                add("ERROR", "embedded_font", full + ": " + str(err))
            if typ == "Type3":
                add("ERROR", "font_type", typ)
            if key not in {"ArialMT", "Arial-BoldMT"}:
                add("ERROR", "font_resource", key)
        traces = p.get_texttrace()
        labels = []
        badtext = set()
        color = set()
        for idx, s in enumerate(traces):
            label = "".join(chr(a[0]) for a in s["chars"]).strip()
            labels.append(label)
            if not label:
                continue
            face = s["font"]
            ttf = faces.get(face)
            size = round(s["size"], 2)
            if not ttf:
                for key, ft in faces.items():
                    if ("Bold" in key) == ("Bold" in face) and face.startswith("Arial"):
                        ttf = ft
                        break
            if re.search(r"[\u4e00-\u9fff\ufffd]", label):
                badtext.add(label)
            if max(s["color"]) > 0.001 or s["opacity"] < 0.999:
                color.add(label)
            if size >= 13.99:
                number.append((label, face, size, s["bbox"]))
            sizes.add(size)
            fonts.add(face)
            dx, dy = s["dir"]
            for code, gid, (x, y), bbox in s["chars"]:
                ch = chr(code)
                if ch.isspace():
                    continue
                if gid == 0:
                    badtext.add(label)
                if ttf and 0 <= gid < len(ttf.getGlyphOrder()):
                    glyph = ttf["glyf"][ttf.getGlyphOrder()[gid]]
                    if hasattr(glyph, "xMin"):
                        f = size / ttf["head"].unitsPerEm
                        pts = [
                            (x + f * (dx * u + dy * v), y + f * (dy * u - dx * v))
                            for u in (glyph.xMin, glyph.xMax)
                            for v in (glyph.yMin, glyph.yMax)
                        ]
                        xs, ys = zip(*pts)
                        bbox = min(xs), min(ys), max(xs), max(ys)
                chars.append((idx, ch, face, size, x, y, bbox))
        if badtext:
            add("ERROR", "glyphs", ", ".join(sorted(badtext))[:300])
        if color:
            add("ERROR", "text_color", ", ".join(sorted(color))[:300])
        if not chars:
            add("ERROR", "no_text", "PDF has no extractable text")
            return [], issues, None, im
        if not fonts.issubset({"ArialMT", "Arial-BoldMT"}):
            add("ERROR", "font_names", ",".join(sorted(fonts)))
        if min(sizes) < 8.99:
            add("ERROR", "font_size", str(sorted(sizes)))
        if letter:
            if len(number) != 1 or number[0][:3] != (letter, "Arial-BoldMT", 14.0):
                add("ERROR", "panel_letter", str(number))
            elif max(number[0][-1][0:2]) > 8:
                add("ERROR", "letter_position", str(number[0][-1]))
            if any(c[3] >= 13.99 and labels[c[0]] != letter for c in chars):
                add("ERROR", "max_size", "Extra heading at 14 pt or larger")
        else:
            if Counter(a[0] for a in number) != Counter(level):
                add("ERROR", "letter_sequence", str([a[0] for a in number]))
        # Bounding boxes of the ink of embedded Arial glyphs, taking rotation into account.
        overlaps = {}
        outside = {}
        grid = defaultdict(list)
        margin = 1e6
        for idx, ch, face, size, x, y, (a, b, c, d) in chars:
            m = min(a, b, w - c, h - d)
            margin = min(margin, m)
            if m < -0.04:
                outside[idx] = min(m, outside.get(idx, 0))
            # Inspect overlapping ink from distinct text runs. Avoid testing within a kerning pair.
            cells = [
                (i, j)
                for i in range(math.floor(a / 12), math.floor(c / 12) + 1)
                for j in range(math.floor(b / 12), math.floor(d / 12) + 1)
            ]
            for key in cells:
                for k, u, v, r, t in grid[key]:
                    if k == idx:
                        continue
                    I = min(r, c) - max(u, a)
                    J = min(t, d) - max(v, b)
                    if I < 0.25 or J < 0.25:
                        continue
                    fraction = I * J / max(0.01, min((r - u) * (t - v), (c - a) * (d - b)))
                    if fraction > 0.085:
                        pair = (k, idx)
                        overlaps[pair] = max(overlaps.get(pair, (0, 0, 0)), (fraction, x, y))
                grid[key].append((idx, a, b, c, d))
        for i, b in outside.items():
            add("ERROR", "text_clipped", f"{labels[i]} exceeds page by {-b:.2f} pt")
        for (i, k), (f, x, y) in overlaps.items():
            add(
                "REVIEW",
                "text_overlap",
                f"{labels[i]} / {labels[k]}   {f:.0%} of smaller glyph box near ({x / MM:.1f}, {y / MM:.1f}) mm",
            )
        for n, o in enumerate(p.get_image_info()):
            a, b, c, d, e, f = o["transform"]
            dpi = min(
                o["width"] * 72 / max(math.hypot(a, b), 0.001),
                o["height"] * 72 / max(math.hypot(c, d), 0.001),
            )
            im.append([path.stem, n + 1, o["width"], o["height"], round(dpi, 2)])
            if dpi < 299:
                add("ERROR", "image_resolution", f"Image {n + 1}: {dpi:.1f} dpi")
            elif dpi < 590:
                add("REVIEW", "image_resolution", f"Image {n + 1}: {dpi:.1f} dpi")
        pix = p.get_pixmap(matrix=pdf.Matrix(2, 2), colorspace=pdf.csGRAY, alpha=False)
        buf = np.frombuffer(pix.samples, dtype=np.uint8).reshape(pix.height, pix.width)
        edge = [
            str(s)
            for s, a in zip(
                ["top", "bottom", "left", "right"], [buf[0], buf[-1], buf[:, 0], buf[:, -1]]
            )
            if (a < 223).any()
        ]
        if edge:
            add("REVIEW", "page_edge", "Non-white ink touches " + ",".join(edge))
        info = [
            path.stem,
            len(chars),
            ",".join(sorted(fonts)),
            min(sizes),
            max(sizes),
            len(im),
            min((i[-1] for i in im), default="vector"),
            round(margin, 2),
        ]
        return chars, issues, info, im


def audit(name, root):
    issues = []
    docs = []
    images = []
    f = root / name
    z = json.loads((f / (name + ".json")).read_text())
    boxes = z["boxes"]
    if sorted(boxes) != list(string.ascii_uppercase[: len(boxes)]):
        issues.append([name, "ERROR", "manifest_sequence", str(list(boxes))])
    if z["width"] > 183.01 or z["height"] > 247.01:
        issues.append([name, "ERROR", "print_size", str([z["width"], z["height"]])])
    total, errs, info, im = scan(
        f / (name + ".pdf"), [0, 0, z["width"] * MM, z["height"] * MM], None, list(boxes)
    )
    issues += errs
    images += im
    if info:
        docs.append(info)
    if not total:
        return issues, docs, images
    indexed = defaultdict(list)
    for i, (_, ch, face, size, x, y, _) in enumerate(total):
        indexed[(ch, face, size)].append((x, y, i))
    used = set()
    for letter, b in boxes.items():
        x0, y0, w, h = [v * MM for v in b]
        tag = name + letter
        if (
            min(x0, y0) < -0.01
            or x0 + w > z["width"] * MM + 0.01
            or y0 + h > z["height"] * MM + 0.01
        ):
            issues.append([tag, "ERROR", "box_bounds", str(b)])
        chars, errs, info, im = scan(f / "panels" / (tag + ".pdf"), [x0, y0, w, h], letter, None)
        issues += errs
        images += im
        if info:
            docs.append(info)
        diff = []
        for idx, ch, face, size, x, y, bb in chars:
            hits = indexed[(ch, face, size)]
            match = min(
                ((abs(a - x - x0) + abs(b - y - y0), i) for a, b, i in hits if i not in used),
                default=(1e9, -1),
            )
            if match[0] > 0.17:
                diff.append(ch)
            else:
                used.add(match[1])
        if diff:
            issues.append(
                [
                    tag,
                    "ERROR",
                    "panel_text_mismatch",
                    f"{len(diff)} text glyphs missing or moved in the composite, including "
                    + "".join(diff)[:100],
                ]
            )
    unmatched = [item[1] for i, item in enumerate(total) if i not in used]
    if unmatched:
        issues.append(
            [
                name,
                "ERROR",
                "composite_text_mismatch",
                f"{len(unmatched)} unmatched composite glyphs including "
                + "".join(unmatched)[:100],
            ]
        )
    return issues, docs, images


def main():
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument("names", nargs="*")
    args.add_argument("--root", type=Path, default=D / "output")
    args.add_argument(
        "--all",
        action="store_true",
        help="Require all 10 main, 14 supplementary and 18 program figures",
    )
    args.add_argument(
        "--strict", action="store_true", help="Also return non-zero for possible overlaps"
    )
    p = args.parse_args()
    selected = [s.upper() for s in p.names] or [
        s for s in names if p.all or (p.root / s / (s + ".json")).exists()
    ]
    if not selected:
        args.error("No manifests available")
    if not set(selected).issubset(names):
        args.error("Supply figure codes such as F6 S7")
    out = D / ("QA" if p.all else "QA_" + selected[0])
    out.mkdir(exist_ok=True)
    stats = []
    imgs = []
    issues = []
    for name in selected:
        try:
            vals, docs, images = audit(name, p.root)
        except Exception as err:
            vals, docs, images = [[name, "ERROR", "parse_error", repr(err)]], [], []
        stats += docs
        imgs += images
        issues += vals
        print(
            f"{name:>4}: {len(docs)} PDFs, {sum(v[1] == 'ERROR' for v in vals)} errors, {sum(v[1] == 'REVIEW' for v in vals)} review flags",
            flush=True,
        )
    table(
        out / "files.tsv",
        [
            "document",
            "glyphs",
            "fonts",
            "min_pt",
            "max_pt",
            "raster_images",
            "min_dpi",
            "minimum_text_margin_pt",
        ],
        stats,
    )
    table(out / "images.tsv", ["document", "image", "width_px", "height_px", "effective_dpi"], imgs)
    table(out / "flags.tsv", ["document", "level", "check", "details"], issues)
    overview = dict(
        figures=selected,
        documents=len(stats),
        errors=sum(v[1] == "ERROR" for v in issues),
        review=sum(v[1] == "REVIEW" for v in issues),
        minimum_font_pt=min((r[3] for r in stats), default=None),
        min_dpi=min((r[-1] for r in imgs), default=None),
        raster_count=len(imgs),
    )
    (out / "audit.json").write_text(json.dumps(overview, indent=2))
    print("Reports:", out)
    return int(bool(overview["errors"] or (p.strict and overview["review"])))


if __name__ == "__main__":
    sys.exit(main())
