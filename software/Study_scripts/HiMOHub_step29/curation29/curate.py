"""Rebuild the 90-plate archive and the narrative selection from V27 and V28."""

from sources import A, V, HERE, P, src, docs, allplates, metric, spans
from pathlib import Path
from collections import defaultdict, Counter
from functools import lru_cache
import csv, re, hashlib, fitz, json

ROOT = HERE.parents[1]


def rel(path):
    return str(path.relative_to(ROOT))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def tsv(path):
    with path.open(encoding="utf8") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def write(path, rows):
    with (HERE / path).open("w", newline="", encoding="utf8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


archive = ["S" + str(i) for i in range(1, 91)]
main = ["F" + str(i) for i in range(1, 9)]
extended = ["X" + str(i) for i in range(1, 7)]
assert set(allplates) == set(archive + main + extended)
assert [len(x) for x in docs] == [79, 11, 6, 8]
link = defaultdict(dict)
panel_defs = defaultdict(dict)
legacy = A / "release/Panel_sources_27.tsv"
routef = V / "release/Figure_map_28.tsv"
routex = V / "release/Extended_map_28.tsv"
captions = V / "release/Legends_28.md"
legend27 = A / "release/Figure_legends.md"
old_input = {*P, legacy, routef, routex, captions, legend27}
for row in tsv(legacy):
    if row["figure"].startswith("S"):
        panel_defs[row["figure"]][row["panel"]] = (row["title"], row["source"])
for row in tsv(routef) + tsv(routex):
    if row["origin"].startswith("S"):
        k = row["origin"]
        letter = row["original"]
        assert letter not in link[k]
        link[k][letter] = (row["figure"], row["panel"])
        panel_defs[k][letter] = (row["title"], rel(V / "output" / k / (k + ".pdf")))
assert set(link) == set(archive[79:])


def dest(k):
    by = defaultdict(list)
    for sub, (r, j) in sorted(link.get(k, {}).items()):
        by[r].append(j)
    return [t + "[" + ",".join(v) + "]" for t, v in by.items()]


for k in archive:
    labels = metric(allplates[k])[-1].split()
    assert sorted(labels) == sorted(panel_defs[k]), (k, labels, panel_defs[k])
    assert "".join(sorted(labels)) == "ABCDEFGHIJKLMNOPQRSTUVWXYZ"[: len(labels)]
titles = {row[1].split()[0]: row[1].split(maxsplit=1)[1] for row in docs[0].get_toc()}
heading = re.compile(r"^#+ (?:Supplementary Fig\. |Figure S|S)(8\d|90)(?: \| |\. )(.*)$", re.M)
titles.update({"S" + k: title.strip() for k, title in heading.findall(captions.read_text())})
assert set(titles) == set(archive), set(archive) - set(titles)
explanations = dict(
    x.strip().split("|", 1) for x in (HERE / "editorial.txt").read_text().splitlines() if x
)
assert list(explanations) == archive[:79]
for k in archive[79:]:
    explanations[k] = (
        "原版源图的全部面板已分配至 "
        + "、".join(dest(k))
        + "。源图保留原排版，精选版只收录重排后的扩展图。"
    )
selected_titles = {}
selection = []
raw = (HERE / "selected_captions.md").read_text()
for k, t in re.findall(r"^## (S\d+|X\d+)\. (.*)$", raw, re.M):
    selection.append(k)
    selected_titles[k] = t
assert len(selection) == len(set(selection)) == 19
assert set(extended).issubset(selection) and set(selection) - set(extended) <= set(archive[:79])
sel_num = {k: i for i, k in enumerate(selection, 1)}
# Each figure legend must cover exactly its own panel letters.
for section in raw.split("\n## ")[1:]:
    k = section.split(".", 1)[0]
    explained = []
    for letters in re.findall(r"\*\*([A-Z,–]+)\*\*", section):
        for pair in letters.split(","):
            explained.extend(chr(t) for t in range(ord(pair[0]), ord(pair[-1]) + 1))
    assert sorted(explained) == sorted(metric(allplates[k])[-1].split()), (k, explained)


def sel_ancestry(k):
    if k.startswith("S"):
        return [k]
    return [s for s in archive[79:] if any(r == k for r, p in link[s].values())]


def page_index(k):
    where = {s for s, p in link.get(k, {}).values() if s in selection}
    if k in selection:
        where.add(k)
    return ",".join(str(i) for i in sorted(sel_num[s] for s in where))


def legend(k):
    n = int(k[1:])
    if n <= 21:
        return rel(legend27) + "#" + k
    if n == 22:
        return rel(legacy) + "#" + k + " (panel titles only)"
    if n <= 79:
        f = A / "output" / k / "Legend.md"
        assert f.is_file()
        old_input.add(f)
        return rel(f)
    return rel(captions) + "#" + k


qa = []


@lru_cache(None)
def original(proj):
    return sha(proj)


def retain(k):
    if k in selection:
        return "selected"
    if k not in link:
        return "archive_only"
    output = sorted(set(t[0] for t, p in link[k].values()))
    return "mapped_to_" + "_and_".join("main" if c == "F" else "extended" for c in output)


mapping = []
panels = []
for i, k in enumerate(archive, 1):
    f, p = src[k]
    path = legend(k)
    labels = []
    for j, (title, evidence) in sorted(panel_defs[k].items()):
        use, l = link[k][j] if k in link else (k, j) if k in selection else ("", "")
        labels.append(j + ">" + use + l if use else j)
        panels.append(
            dict(
                original=k,
                original_panel=j,
                title=title,
                archive_page=i,
                destination=use,
                destination_panel=l,
                selected_page=sel_num.get(use, ""),
                panel_source=evidence,
            )
        )
    mapping.append(
        dict(
            original=k,
            title=titles[k],
            archive_page=i,
            original_pdf=rel(f),
            source_page=p,
            original_legend=path,
            panel_count=len(panel_defs[k]),
            status=retain(k),
            selected_pages=page_index(k),
            mapping=" ".join(labels) if k in link else "unchanged" if k in selection else "",
            rationale_zh=explanations[k],
            pdf_sha256=original(f),
        )
    )
write("mapping.tsv", mapping)
write("panel_map.tsv", panels)
selected_rows = []
for i, k in enumerate(selection, 1):
    f, p = src[k]
    ancestors = sel_ancestry(k)
    crosswalk = " ".join(
        row["original"]
        + row["original_panel"]
        + ">"
        + row["destination"]
        + row["destination_panel"]
        for row in panels
        if row["destination"] == k
    )
    selected_rows.append(
        dict(
            selected_page=i,
            figure=k,
            title=selected_titles[k],
            origin=",".join(ancestors),
            source_pdf=rel(f),
            source_page=p,
            source_sha256=original(f),
            panel_map=crosswalk,
        )
    )
write("selected_order.tsv", selected_rows)
(HERE / "Selected.md").write_text(raw)


def raster(p):
    pix = p.get_pixmap(matrix=fitz.Matrix(1, 1), alpha=False)
    return hashlib.sha256(pix.samples).hexdigest()


def make(filename, order, names):
    out = fitz.open()
    bookmarks = []
    labels = []
    title = (
        "HiMOHub historical supplementary archive"
        if filename == "all90"
        else "HiMOHub selected supplementary figures"
    )
    for no, k in enumerate(order, 1):
        f, p = src[k]
        out.insert_pdf(
            docs[P.index(f)],
            from_page=p - 1,
            to_page=p - 1,
            links=False,
            annots=False,
            widgets=False,
        )
        bookmarks.append([1, k + "  " + names[k], no])
        labels.append({"startpage": no - 1, "prefix": k, "style": ""})
    out.set_toc(bookmarks)
    out.set_page_labels(labels)
    out.set_metadata(
        dict(title=title, subject="Original panel labels and source identifiers retained")
    )
    tmp = HERE / (filename + ".stage.pdf")
    out.save(tmp, garbage=3, deflate=True, no_new_id=True)
    out.close()
    with fitz.open(tmp) as checked:
        assert checked.get_toc() == bookmarks
        for n, (page, k) in enumerate(zip(checked, order), 1):
            original_page = allplates[k]
            assert page.get_label() == k, (page.get_label(), k)
            assert page.rect == original_page.rect
            assert page.get_text() == original_page.get_text(), k
            pixsha = raster(page)
            assert pixsha == raster(original_page), k
            fonts, minimum, maximum, colors, letters = metric(page)
            arr = sorted(letters.split())
            assert "".join(arr) == "ABCDEFGHIJKLMNOPQRSTUVWXYZ"[: len(arr)]
            ink = spans(page)
            letter_ok = all(
                s["font"] == "Arial-BoldMT" and round(s["size"], 1) == 14.0
                for s in ink
                if s["size"] > 12
            )
            if filename == "selected":
                assert (
                    fonts == "Arial-BoldMT,ArialMT"
                    and minimum >= 9
                    and maximum == 14
                    and colors == 0
                    and letter_ok
                ), (k, fonts, minimum, maximum, colors)
                assert not re.search(
                    r"\bPF\d{3}\b|unassigned|unknown|\bT\.06\b|LEF1\+", page.get_text(), re.I
                )
                assert sum(r["destination"] == k for r in panels) == len(arr)
            qa.append(
                dict(
                    file=filename + ".pdf",
                    page=n,
                    figure=k,
                    panels=len(arr),
                    width_mm=round(page.rect.width * 25.4 / 72, 2),
                    height_mm=round(page.rect.height * 25.4 / 72, 2),
                    fonts=fonts,
                    min_pt=minimum,
                    max_pt=maximum,
                    nonblack_text_colors=colors,
                    letters_ok=letter_ok,
                    text_equal=True,
                    render_equal_72dpi=True,
                    render_sha256=pixsha,
                )
            )
    tmp.replace(HERE / (filename + ".pdf"))


make("all90", archive, titles)
make("selected", selection, selected_titles)
write("pdf_checks.tsv", qa)
(HERE / "sources.sha256").write_text(
    "".join(f"{sha(f)}  ../../{rel(f)}\n" for f in sorted(old_input))
)
report = dict(
    archive=len(archive),
    selected=len(selection),
    legacy_selected=len(selection) - 6,
    archived_panels=len(panels),
    selected_panels=sum(r["panels"] for r in qa if r["file"] == "selected.pdf"),
    main_mapped=sum(r["destination"].startswith("F") for r in panels),
    extended_mapped=sum(r["destination"].startswith("X") for r in panels),
    status=dict(Counter(row["status"] for row in mapping)),
    render_verified=len(qa),
)
print(json.dumps(report, indent=2))
(HERE / "summary.json").write_text(json.dumps(report, indent=2) + "\n")
