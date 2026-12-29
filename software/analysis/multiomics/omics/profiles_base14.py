from pathlib import Path
import pandas as pd, numpy as np, json

P = Path(__file__).resolve().parent
A = P.parent.parent
d = A / "source_registry/tables"


def read(f):
    return pd.read_table(f, keep_default_na=False, dtype=str)


reg = json.loads((P.parent / "portal/explorer/registry.json").read_text())
ex = {(r["project"], r["assay"]) for r in json.loads((P / "extra.json").read_text())}
v = read(P / "profiles_coverage_initial.tsv")
cats = ["Bulk RNA", "Microarray", "Small RNA", "Targeted RNA", "Other ncRNA"]
v = v[
    (v.access == "registration")
    & v.assay.isin(cats)
    & ~v.apply(lambda r: (r.project, r.assay) in ex, axis=1)
]
f = read(d / "manifest.tsv")
f = f.assign(project=f.projects.str.split("|", regex=False)).explode("project")
f = f.merge(v[["idx", "project", "assay"]], on="project")
f = f.merge(
    read(d / "file_index.tsv")[["file_id", "disposition", "normalized_relative"]], on="file_id"
)
f["expected_bytes"] = f.expected_bytes.astype("int64")
