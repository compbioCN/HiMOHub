"""Release without re-rendering. Run inside multi-omics with source env.sh && python build14.py.
--preview accepts missing figures. --metadata-only skips PDF collation and QA.
"""

import argparse, csv, hashlib, json, os, re, shutil, tempfile, unicodedata
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import pymupdf as pdf
import qa_pdf as qa
from atlas13.display import expand

base = Path(__file__).resolve().parent
os.chdir(base)
old = Path("../program_catalog")
dest = Path("release")
main = [f"F{i}" for i in range(1, 11)]
sup = [f"S{i}" for i in range(1, 22)]
all_names = main + sup


def read(p):
    with open(p, encoding="utf-8-sig") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write(p, rows, fields=None):
    with open(p, "w", encoding="utf8", newline="") as f:
        t = csv.DictWriter(
            f,
            fieldnames=fields or list(rows[0]),
            delimiter="\t",
            extrasaction="ignore",
            lineterminator="\n",
        )
        t.writeheader()
        t.writerows(rows)


def dig(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def src(n, suf=".pdf"):
    return Path("output", n, n + suf)


def updated(k, by):
    d = {}
    for f in sorted(Path(".").glob("*/" + k + ".tsv")):
        if f.parent.name in ["release", "output", "review", "QA", "atlas13"]:
            continue
        for r in read(f):
            if by not in r:
                continue
            key = r[by]
            if key in d and r != d[key]:
                raise RuntimeError(f"Duplicate {by} {key} in {f}")
            d[key] = r
    return d


def migrate(path):
    p = Path(path)
    return str(p if p.is_absolute() or p.exists() or not path else old / p)


def catalog(out, names, z):
    prev = {r["panel"]: r for r in read(old / "release/panel_index.tsv")}
    original = {r["figure"]: r for r in read(old / "release/findings.tsv")}
    eng = dict(
        re.findall(r"^##\s+(\w+)\s+(.+)$", (old / "release/Figure_legends.md").read_text(), re.M)
    )
    eng.update(
        F1="Human inflammation atlas across tissues and molecular assays",
        F2="Cross-disease programs and cell states",
        F9="Inflammation and cytotoxic lymphocyte activity in blood and local tissues",
        S15="Program coupling by diagnosis and across longitudinal series",
    )
    res = updated("results", "figure")
    ps = updated("panels", "panel")
    stats = updated("stats", "panel")
    rows = []
    notes = []
    flags = []
    changed = {"F1", "S1", "F9", "F10", "S15", "S16", "S17"}
    questions = {
        "F1": "图谱覆盖哪些组织、细胞类型与多组学测量？",
        "F9": "相同的炎症表型在血液和局部组织中与细胞毒程序有何关系？",
        "S15": "炎症与细胞毒程序的关系如何随组织、病种与治疗而变？",
    }
    for n in names:
        original_note = original.get(n, {})
        note = res.get(n, {}).copy()
        if not note:
            note = original_note.copy() if n not in changed else {}
        note["figure"] = n
        if n not in changed and "question" not in note:
            note["question"] = original_note.get("question", "")
        note.setdefault("question", questions.get(n, ""))
        if note.get("english_title") or note.get("title_en"):
            eng[n] = note.get("english_title") or note.get("title_en")
        if not note.get("summary") or not note.get("title"):
            flags.append((n, "missing finding"))
        if n == "S11":
            note["summary"] = note["summary"].replace(
                "旧版冻结测试为 90/120。新版另复算 96 项跨病种结果和 702 个删除对照。",
                "原版在 120 道题中答对 90 道。扩充中英文规则后，相同 120 道题均通过回归测试。题目已用于开发，不能当作独立评测。",
            )
        notes.append(note)
        if (
            n in changed
            and n not in ["F1", "F9", "S15"]
            and not note.get("english_title")
            and not note.get("title_en")
        ):
            eng[n] = ""
        if not eng.get(n):
            eng[n] = expand(z[n].get("titles", {}).get("A", "") or "HiMOHub")
        for letter in z[n]["boxes"]:
            code = n + letter
            q = prev.get(code, {})
            keep = q and n not in changed
            if n == "F2" and code not in ps:
                before = json.loads((old / src(n, ".json")).read_text())
                oldname = before.get("titles", {}).get(letter, "*")
                if z[n]["titles"].get(letter, "") != oldname:
                    keep = False
            v = ps.get(code, q if keep else {})
            if not v.get("legend"):
                flags.append((code, "missing legend"))
            t = stats.get(code, {})
            if not t and keep and code not in ps:
                t = dict(test=q.get("test"), data=q.get("stats_data"), detail=q.get("detail"))
            if not t.get("test"):
                flags.append((code, "missing statistics"))
            dp = migrate(v.get("data", ""))
            sp = migrate(t.get("data", ""))
            if not Path(dp).is_file() or not Path(sp).is_file():
                flags.append((code, "missing data file " + dp + " or " + sp))
            txt = lambda s: expand(s or "").strip()
            rows.append(
                dict(
                    panel=code,
                    figure=n,
                    data=dp,
                    legend=txt(v.get("legend")),
                    heading=txt(z[n].get("titles", {}).get(letter, "")),
                    source=Path(dp).name,
                    panel_pdf=f"output/{n}/panels/{code}.pdf",
                    composite=str(src(n)),
                    test=txt(t.get("test")),
                    stats_data=sp,
                    detail=txt(t.get("detail")),
                )
            )
    write(out / "panel_index.tsv", rows)
    write(
        out / "panel_statistics.tsv",
        [
            dict(panel=x["panel"], test=x["test"], data=x["stats_data"], detail=x["detail"])
            for x in rows
        ],
    )
    write(out / "findings.tsv", notes, ["figure", "question", "title", "summary"])
    write(out / "catalog_flags.tsv", [dict(id=q, problem=t) for q, t in flags], ["id", "problem"])
    en = []
    cn = []
    for n, note in zip(names, notes):
        en.append("## " + n + "  " + eng[n])
        cn.append("## " + n + "  " + note.get("title", ""))
        if note.get("question"):
            cn.append(note["question"])
        cn.append(note.get("summary", ""))
        for r in rows:
            if r["figure"] == n:
                en.append("**" + r["panel"][-1] + "**  " + r["legend"])
    for doc, heading, items in [
        ("Figure_legends", "HiMOHub figure legends", en),
        ("Research_findings_CN", "HiMOHub 研究发现", cn),
    ]:
        (out / (doc + ".md")).write_text("# " + heading + "\n\n" + "\n\n".join(items) + "\n")
        write_pdf(out / (doc + ".pdf"), heading, items, doc.endswith("_CN"))
    print(len(notes), "figures,", len(rows), "panels,", len(flags), "catalog flags", flush=True)
    return eng, len(flags), len(rows)


def write_pdf(path, heading, items, cn):
    fonts = Path(os.environ.get("HIMOHUB_ARIAL_DIR", str(Path.home() / "arial_fonts")))
    doc = pdf.open()
    ttf = {
        "Reg": pdf.Font(fontfile=str(fonts / "ARIAL.TTF")),
        "Bld": pdf.Font(fontfile=str(fonts / "ARIALBD.TTF")),
    }
    chinese = Path("/usr/share/fonts/truetype/droid/DroidSansFallbackFull.ttf")
    if cn:
        ttf["CJK"] = pdf.Font(fontfile=str(chinese))
    dark = (0.06, 0.14, 0.25)

    def newpage():
        page = doc.new_page(width=595, height=842)
        for nm, font in ttf.items():
            page.insert_font(fontname=nm, fontbuffer=font.buffer)
        page.insert_text(
            (42, 42),
            "HiMOHub     /     " + ("Research findings" if cn else "Figure legends"),
            fontname="Bld",
            fontsize=10,
            color=dark,
        )
        page.insert_text((523, 42), str(len(doc)), fontname="Reg", fontsize=10, color=dark)
        page.draw_line((42, 52), (553, 52), color=dark, width=0.6)
        return page, 80

    page, y = newpage()
    for text in items:
        head = text.startswith("## ")
        bold = "Bld" if head else "Reg"
        size = 13 if head else 10.3
        t = text.removeprefix("## ").replace("**", "")
        lines = []
        line = []
        w = 0
        for token in re.findall(r"[!-~]+[ ]?|.", t):
            font = "CJK" if cn and not ttf[bold].has_glyph(ord(token[0])) else bold
            dw = ttf[font].text_length(token, fontsize=size)
            if w + dw > 509 and line:
                lines.append(line)
                line = []
                w = 0
            if line and line[-1][0] == font:
                line[-1][1] += token
            else:
                line.append([font, token])
            w += dw
        if line:
            lines.append(line)
        lead = 19 if head else 15.5
        if y + lead * len(lines) + (68 if head else 0) > 801:
            page, y = newpage()
        if head and y > 81:
            y += 8
        for line in lines:
            x = 42
            for nm, s in line:
                page.insert_text(
                    (x, y), s, fontname=nm, fontsize=size, color=dark if head else (0, 0, 0)
                )
                x += ttf[nm].text_length(s, fontsize=size)
            y += lead
        y += 7
    doc.subset_fonts()
    doc.save(path, garbage=3, deflate=True)
    doc.close()


def collate(out, key, names, eng, z):
    if not names:
        return
    path = out / ("HiMOHub_" + key + ".pdf")
    doc = pdf.open()
    for n in names:
        with pdf.open(src(n)) as one:
            assert len(one) == 1, n
            doc.insert_pdf(one)
    doc.set_toc([[1, n + "  " + eng[n], i + 1] for i, n in enumerate(names)])
    doc.set_metadata(dict(title="HiMOHub " + key + " figures", author="HiMOHub"))
    doc.save(path, garbage=3, deflate=True)
    doc.close()
    with pdf.open(path) as result:
        assert len(result) == len(names)
        for n, page in zip(names, result):
            with pdf.open(src(n)) as one:
                assert one[0].rect == page.rect and one[0].get_text() == page.get_text(), n
                assert one[0].get_pixmap().digest == page.get_pixmap().digest, n
    print(path.name, len(names), "verified pages", flush=True)


def audit(n):
    return qa.audit(n, base / "output")


def runqa(out, names, jobs):
    issues = []
    docs = []
    imgs = []
    with ProcessPoolExecutor(max_workers=jobs) as ex:
        for f, (flags, d, i) in zip(names, ex.map(audit, names)):
            issues += flags
            docs += d
            imgs += i
            print(f, len(d), "files", len(flags), "flags", flush=True)
    for file, header, rows in [
        (
            "qa_files",
            "document glyphs fonts min_pt max_pt raster_images min_dpi minimum_text_margin_pt",
            docs,
        ),
        ("qa_flags", "document level check details", issues),
        ("qa_images", "document image width_px height_px effective_dpi", imgs),
    ]:
        qa.table(out / (file + ".tsv"), header.split(), rows)
    return dict(
        documents=len(docs),
        errors=sum(r[1] == "ERROR" for r in issues),
        review=sum(r[1] == "REVIEW" for r in issues),
        min_pt=min(r[3] for r in docs),
        min_dpi=min((r[-1] for r in imgs), default=None),
    )


def build():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--preview", action="store_true")
    parser.add_argument("--metadata-only", action="store_true")
    parser.add_argument("--jobs", type=int, default=4)
    args = parser.parse_args()
    names = [n for n in all_names if src(n).exists()]
    missing = [n for n in all_names if n not in names]
    if missing and not args.preview:
        raise SystemExit("Missing " + str(missing) + ". For work in progress use --preview.")
    target = dest / "preview" if args.preview else dest
    target.mkdir(parents=True, exist_ok=True)
    z = {n: json.loads(src(n, ".json").read_text()) for n in names}
    with tempfile.TemporaryDirectory(dir=target) as tmp:
        out = Path(tmp)
        eng, flags, num = catalog(out, names, z)
        if not args.metadata_only:
            for key, seq in [("main", main), ("supplement", sup)]:
                collate(out, key, [n for n in seq if n in names], eng, z)
            info = runqa(out, names, args.jobs)
            info.update(figures=names, missing=missing, catalog_flags=flags, panels=num)
            (out / "qa_summary.json").write_text(json.dumps(info, indent=2))
            print(info)
            paths = [
                p
                for n in names
                for p in [
                    src(n),
                    src(n, ".json"),
                    *[src(n).parent / "panels" / (n + a + ".pdf") for a in z[n]["boxes"]],
                ]
            ]
            (out / "SHA256SUMS_14").write_text(
                "".join(dig(p) + "  " + str(p) + "\n" for p in paths)
                + "".join(
                    dig(p) + "  " + str(target / p.name) + "\n" for p in sorted(out.iterdir())
                )
            )
        for path in out.iterdir():
            os.replace(path, target / path.name)
        if not args.preview and (flags or (not args.metadata_only and info["errors"])):
            raise SystemExit("Review catalog_flags.tsv and qa_flags.tsv.")


if __name__ == "__main__":
    build()
