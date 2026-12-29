"""Compose by native page transfer. Source labels remain searchable in bookmarks."""

from pathlib import Path
import pandas as pd, pymupdf as pdf, json, shutil, hashlib, re
from collections import Counter

W = Path(__file__).resolve().parents[1]
D = W / "release"
V = W.parent / "response_endotypes/release"
C = W / "curation29"


def table(f):
    return pd.read_csv(f, sep="\t", keep_default_na=False)


def save(t, f):
    t.to_csv(D / f, sep="\t", index=False, lineterminator="\n")


overview = table(C / "mapping.tsv")
sel = table(C / "selected_order.tsv")
print(sel.columns)
new = {
    "S91": "IFN and S100 expression across cell lineages",
    "S92": "Regional histological injury and matched blood",
    "S93": "Anatomical specificity of mucosal RNA",
    "S94": "One-year changes and clinical outcomes in ulcerative colitis",
    "S95": "Task difficulty and resource use in HiMOAgent",
    "F9": "From S100 expression to paired clinical samples in HiMOHub",
}
base = V / "HiMOHub_main28.pdf"
panels = table(V / "Figure_map_28.tsv")
old = {i: panels[panels.figure == i] for i in panels.figure.unique()}
full = [
    (C / "all90.pdf", int(t.archive_page) - 1, t.original, t.title) for t in overview.itertuples()
]
orig = {}
for key, title in new.items():
    f = W / "output" / key / (key + ".pdf")
    orig[key] = f, 0, key, title
    if key == "F9":
        continue
    full.append(orig[key])
    targeted = key in ["S91", "S92", "S93"]
    dest = {"S91": "F5", "S92": "F7", "S93": "F8", "S94": "S94", "S95": "S95"}[key]
    acc = json.loads(f.with_suffix(".json").read_text())["boxes"]
    overview.loc[len(overview)] = [
        key,
        title,
        len(full),
        "clinical_and_agent_studies/output/" + key + "/" + key + ".pdf",
        1,
        ("biology29" if key < "S93" else "clinical29" if key < "S95" else "review") + "/Legend.md",
        len(acc),
        "main" if targeted else "selected",
        "" if targeted else len(full) - 71,
        " ".join(key + i + ">" + dest + i for i in acc),
        {
            "F5": "大类与谱系表达",
            "F7": "受试者内的局灶损伤",
            "F8": "取样部位与测量结果",
            "S94": "治疗随访和临床结局",
            "S95": "新题测评和资源开销",
        }[dest],
        hashlib.sha256(f.read_bytes()).hexdigest(),
    ]
oldtitles = {
    int(k): t
    for k, t in re.findall(
        r"^# Figure (\d+)\. (.*)$", (V / "Legends_28.md").read_text(), flags=re.M
    )
}


def legacy(i, idx=None):
    return base, i - 1, idx or "F" + str(i), oldtitles[i]


def promoted(n, m):
    f, ii, k, t = orig["S" + str(n)]
    return f, ii, "F" + str(m), t


main = [legacy(i) for i in range(1, 5)] + [
    promoted(91, 5),
    legacy(6),
    promoted(92, 7),
    promoted(93, 8),
]
extended = [(C / "selected.pdf", i, row.iloc[1], row.iloc[2]) for i, row in sel.iterrows()] + [
    legacy(5, "X7"),
    legacy(7, "X8"),
    legacy(8, "X9"),
    orig["S94"],
    orig["S95"],
]
assert len(set((f, i) for f, i, _, _ in main + extended)) == 32
source = table(C / "panel_map.tsv")
for i, row in overview.iloc[:90].iterrows():
    t = row["mapping"]
    for fr, to in [("F5", "X7"), ("F7", "X8"), ("F8", "X9")]:
        if fr in t:
            overview.loc[i, "rationale_zh"] += f" 本版原{fr}移至{to}。"
        t = t.replace(">" + fr, ">" + to)
    overview.loc[i, "mapping"] = t
for i in range(79, 90):
    r = overview.loc[i]
    mapping = r["mapping"]
    pages = [str(j + 1) for j, (_, _, name, _) in enumerate(extended) if ">" + name in mapping]
    overview.loc[i, "selected_pages"] = " ".join(pages)
    if ">X" in mapping:
        overview.loc[i, "status"] = "distributed" if ">F" in mapping else "extended"
save(overview, "Figure_index29.tsv")
dirs = []


def merge(name, lst):
    out = pdf.open()
    toc = []
    book = []
    cache = {}
    for j, (f, i, key, title) in enumerate(lst):
        if f not in cache:
            cache[f] = pdf.open(f)
        src = cache[f]
        out.insert_pdf(src, from_page=i, to_page=i, links=(key == "F9"), annots=False)
        toc.append([1, key + "   " + title, j + 1])
        book.append(dict(startpage=j, prefix=key, style=""))
        dirs.append(
            dict(
                file=name,
                page=j + 1,
                figure=key,
                title=title,
                source=str(f.relative_to(W.parent)),
                original_page=i + 1,
            )
        )
    out.set_toc(toc)
    out.set_page_labels(book)
    out.set_metadata(
        {"title": "HiMOHub • " + name, "subject": "Human inflammation across diseases"}
    )
    dest = D / name
    out.save(dest, garbage=3, deflate=True, no_new_id=True)
    out.close()
    with pdf.open(dest) as check:
        assert len(check) == len(lst)
        for j, (f, i, k, t) in enumerate(lst):
            a = check[j]
            b = cache[f][i]
            assert a.rect == b.rect and a.get_text() == b.get_text() and a.get_label() == k
            assert a.get_pixmap(dpi=60).digest == b.get_pixmap(dpi=60).digest
    print(name, len(lst), flush=True)


merge("HiMOHub_main29.pdf", main)
merge("HiMOHub_working29.pdf", main + [orig["F9"]])
merge("HiMOHub_selected29.pdf", extended)
merge("HiMOHub_archive29.pdf", full)
shutil.copyfile(orig["F9"][0], D / "Figure9.pdf")
shutil.copyfile(orig["S95"][0], D / "S95.pdf")
save(pd.DataFrame(dirs), "Reading_order29.tsv")
rows = []
for ff, v in old.items():
    for j in v.itertuples():
        key = {"F5": "X7", "F7": "X8", "F8": "X9"}.get(ff, ff)
        rows.append(
            dict(
                figure=key,
                panel=j.panel,
                original="V28 " + ff + j.panel,
                source="V27 " + j.origin + j.original
                if j.origin.startswith("F")
                else j.origin + j.original,
                title=j.title,
            )
        )
for k in new:
    for l, t in json.loads(orig[k][0].with_suffix(".json").read_text())["titles"].items():
        rows.append(
            dict(
                figure={"S91": "F5", "S92": "F7", "S93": "F8"}.get(k, k),
                panel=l,
                original=k + l,
                source=k + l,
                title=t,
            )
        )
save(pd.DataFrame(rows), "Updated_panels29.tsv")
