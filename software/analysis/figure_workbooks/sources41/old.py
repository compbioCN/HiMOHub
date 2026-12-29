"""Renumber pre-existing aggregate source workbooks without changing stored values, formatting or source links."""

import os, re, csv, shutil, json, hashlib
from pathlib import Path
from zipfile import ZipFile, ZIP_DEFLATED
from collections import defaultdict
from xml.etree import ElementTree as ET
from html import unescape

D = Path(__file__).resolve().parent
W = D.parent
S = W / "Submission"
src = S / "Source_Data"
src.mkdir(parents=True, exist_ok=True)
inputs = Path(os.environ.get("HIMO_STUDY_ROOT", W.parent))
P = inputs / "source_tables"
N = inputs / "shared_response_figures"
old = P / "Submission"
M = json.loads((W / "map.json").read_text())
I = {data: k for k, data in M.items()}


def label(f, abbr=False):
    style, num = re.fullmatch("(SupFig|EDFig|Fig)([0-9]+)", f).groups()
    return {
        "Fig": ("Fig. " if abbr else "Figure "),
        "EDFig": "Extended Data Fig. ",
        "SupFig": "Supplementary Fig. ",
    }[style] + num


def legacy(f):
    return f.startswith(("Fig", "EDFig", "SupFig"))


assert sum(map(legacy, I)) == 43
maps = {
    "Figures 7 and 8, Extended Data Figs. 5 and 6 and Supplementary Figs. 23": "Fig. 5, Extended Data Figs. 6 and 7 and Supplementary Figs. 23",
    "Supplementary Figs. 23–25. See Supplementary Tables": "Supplementary Figs. 23–25 and 28. See Supplementary Tables",
}
for key, val in I.items():
    if not legacy(key):
        continue
    maps[key + ".xlsx"] = val + ".xlsx"
    for abbr in [False, True]:
        maps[label(key, abbr)] = label(val, abbr)
rx = re.compile(
    "(?<![A-Za-z0-9])("
    + "|".join(
        map(
            re.escape,
            sorted(
                [k for k in maps if "Supplementary Figs. 23–25." not in k], key=len, reverse=True
            ),
        )
    )
    + ")(?![0-9])"
)


def replace(t):
    x = rx.sub(lambda m: maps[m[0]], t)
    x = x.replace(
        "Supplementary Figs. 23–25. See Supplementary Tables",
        "Supplementary Figs. 23–25 and 28. See Supplementary Tables",
    )
    x = x.replace(
        "Supplementary Figs. 23&#8211;25. See Supplementary Tables",
        "Supplementary Figs. 23&#8211;25 and 28. See Supplementary Tables",
    )
    x = x.replace(
        "Supplementary Table 5 covers additional sources.",
        "Supplementary Tables 5 and 6 cover additional sources.",
    )
    return x


def remap():
    output = []
    for p in sorted(old.rglob("*.xlsx")):
        if p.name.startswith("~$"):
            continue
        q = S / p.relative_to(old)
        if p.parent.name == "Source_Data":
            q = q.with_name(I[p.stem] + ".xlsx")
        n = 0
        with ZipFile(p) as z, ZipFile(q, "w", compression=ZIP_DEFLATED, compresslevel=5) as x:
            for f in z.namelist():
                xml = z.read(f)
                if f.endswith((".xml", ".rels")) and b"Fig" in xml:
                    upd = replace(xml.decode()).encode()
                    if upd != xml:
                        n += 1
                        assert xml.count(b"<row ") == upd.count(b"<row ")
                        ET.fromstring(upd)
                        xml = upd
                x.writestr(f, xml)
        if p.stem in I and p.stem != I[p.stem]:
            assert n > 0, (p, q)
        output.append([p.name, q.name, n])
    with (D / "remapping.tsv").open("w") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["earlier", "current", "changed worksheets"])
        w.writerows(output)
    for f in ["Fig1C_coordinates.zip", "S2_density.npz"]:
        shutil.copyfile(old / "Source_Data" / f, src / f)
    print("Updated legacy files", len(output))


if __name__ == "__main__":
    remap()
