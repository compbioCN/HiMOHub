"""Coverage-weighted subtype program profiles for the web and workbook."""

import csv, json, os, sys
from collections import Counter
from pathlib import Path
import numpy as np, pandas as pd
from openpyxl import load_workbook
from openpyxl.styles import Font, Alignment

OUT = Path(__file__).resolve().parent
BASE = OUT.parent
ROOT = BASE.parent
SRC = ROOT / "cellular_landscape"
sys.path.insert(0, str(BASE))
import groups67 as g

os.umask(0o077)
m = json.loads((SRC / "landscape/data.json").read_text())
raw = m["clusters"]
counts = Counter()
for i in range(260):
    for r in g.rows(i, "subtype"):
        counts[r["label"]] += r["n"]
a = pd.DataFrame(raw, columns=["id", "label", "lineage", "n", "color"]).set_index("id")
labels = list(a.label.unique())
assert set(labels) == set(counts) and a.n.sum() == 23031807
new = []
subtypes = {}
for name in labels:
    part = a.loc[a.label == name]
    line = part.lineage.unique()
    assert len(line) == 1 and part.n.sum() == counts[name]
    key = "|".join(part.index)
    subtypes[name] = key
    new.append([key, name, line[0], counts[name], g.COLORS[name]])
catalog = pd.read_table(SRC / "landscape/catalog.tsv")
assert list(catalog.name) == m["labels"]


def raw_table(key):
    return pd.read_table(ROOT / f"program_families/atlas/cluster_{key}.tsv", index_col=0).loc[
        a.index, catalog.signature
    ]


def pool(x):
    return x.groupby(a.label, sort=False).sum().loc[labels].T


n = raw_table("coverage")
x = raw_table("score")
assert np.array_equal(n.T.to_numpy(), m["cover"])
assert not ((n > 0) & x.isna()).any().any()
coverage = pool(n)
scores = pool(n * x) / coverage.where(coverage > 0)
assert np.array_equal(coverage.sum(axis=1), n.sum(axis=0))
assert np.allclose((coverage * scores).sum(axis=1), (x * n).sum(axis=0))
z = scores.sub(scores.mean(axis=1), axis=0).div(scores.std(axis=1, ddof=0), axis=0)
assert np.allclose(z.mean(axis=1), 0) and np.allclose(z.std(axis=1, ddof=0), 1)
m.update(
    clusters=new,
    cover=coverage.values.tolist(),
    subtypes=json.loads(z.round(6).to_json(orient="values")),
)
(OUT / "landscape.json").write_text(json.dumps(m, ensure_ascii=False, allow_nan=False))
# The browser reads workspace.js directly from this directory.
# Standalone HTML is packaged separately from the numeric tables.
wb = load_workbook(SRC / "release/Program_landscape.xlsx")
sheet = wb["subtype"]
sheet.delete_rows(2, sheet.max_row - 1)
sheet["B1"] = "source_cluster_ids"
sheet.column_dimensions["B"].width = 40
for j, name in enumerate(m["labels"]):
    for k, label in enumerate(labels):
        s = float(scores.iat[j, k])
        v = float(z.iat[j, k])
        n = int(coverage.iat[j, k])
        sheet.append([name, subtypes[label], s if n else None, v if n else None, n, label])
sheet.auto_filter.ref = sheet.dimensions
sheet.column_dimensions["F"].width = max(map(len, labels)) + 3
peak = scores.idxmax(axis=1).tolist()
for j, name in enumerate(m["labels"]):
    assert wb["catalog"].cell(j + 2, 1).value == name
    wb["catalog"].cell(j + 2, 10).value = peak[j]
wb["catalog"]["L1"] = "source_groups_BH"
wb["recurrence"].title = "source_recurrence"
wb["source_recurrence"]["A1"] = "source_group"
s = wb.create_sheet("Scope")
s.column_dimensions["A"].width = 24
s.column_dimensions["B"].width = 108
for row in [
    ("Sheet", "Scope"),
    (
        "subtype",
        f"{len(labels)} named subtypes, {len(raw)} original cluster IDs and 23,031,807 profiles. The label column identifies the subtype.",
    ),
    (
        "score",
        "Each program uses the number of profiles scored in each original cluster as weights. The measured column sums those counts.",
    ),
    (
        "z",
        "Each program is standardized across the displayed subtypes with measured scores, with population standard deviation.",
    ),
    (
        "source_recurrence",
        "Original cross-disease tests retain the source groups and correction family. The source_groups_BH column in catalog refers to those tests.",
    ),
    ("lineage", "The 33 atlas cell classes and their scores are unchanged."),
]:
    s.append(row)
    s.row_dimensions[s.max_row].height = 31
for t in wb:
    for c in t[1]:
        c.font = Font(name="Arial", bold=True, color="000000")
for row in s:
    for c in row:
        c.alignment = Alignment(wrap_text=True, vertical="center")
s.freeze_panes = "B2"
tmp = OUT / "Program_landscape.xlsx.tmp"
wb.save(tmp)
tmp.replace(OUT / "Program_landscape.xlsx")
print(
    "Program scores",
    z.shape,
    "Measured",
    int(np.isfinite(z).sum().sum()),
    "Peak updates",
    int((catalog.peak_subtype != peak).sum()),
)
