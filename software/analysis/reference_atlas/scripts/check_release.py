from source import *
import hashlib, sqlite3, zipfile
import openpyxl, h5py, numpy as np
from collections import Counter

d = Path("release")
z = Path("report")
db = sqlite3.connect("file:release/HiMOHub_atlas.sqlite?mode=ro", uri=True)
assert db.execute(
    "SELECT count(*),sum(n) FROM cluster WHERE kind !='unresolved_pool'"
).fetchone() == (324, 26975847)
assert db.execute(
    "SELECT count(distinct name),count(*),sum(n) FROM cluster WHERE kind='named_cluster'"
).fetchone() == (176, 258, 23031807)
assert db.execute("SELECT count(*) FROM project").fetchone()[0] == 379
with h5py.File(d / "HiMOHub.h5ad") as h:
    o = h["obs"]

    def get(k):
        x = o[k]
        return x["categories"].asstr()[:], x["codes"][:]

    a, code = get("cluster")
    b, lbl = get("subtype")
    cc, co = get("confidence")
    pairs = {k: (n, f) for k, n, f in db.execute("SELECT cluster,name,confidence FROM cluster")}
    for label, v in [(b, lbl), (cc, co)]:
        ords = {g: i for i, g in enumerate(label)}
        m = np.array([ords[pairs[k][int(label is cc)]] if k in pairs else -1 for k in a])
        assert np.array_equal(m[code], v)
    r = json.loads((d / "verified.json").read_text())
    assert len(code) == r["row_count"]
    count = sum(
        int(np.isfinite(h["obsm/X_umap_within"][i : i + 500000, 0]).sum())
        for i in range(0, len(code), 500000)
    )
    assert count == 27212241
    print("paired H5AD and SQLite", count, len(pairs))
wb = openpyxl.load_workbook(z / "HiMOHub_atlas_inventory.xlsx", read_only=True, data_only=True)
assert wb["亚群命名"].max_row == 356 and wb["项目清单"].max_row == 383
assert sum(row[4] for row in wb["亚群命名"].iter_rows(min_row=5, values_only=True)) == 27327813
print("Excel OK")
files = (
    ["README.md"]
    + [
        "release/" + p
        for p in [
            "README.md",
            "clinical_groups.tsv",
            "technologies.tsv",
            "verified.json",
            "lineages.tsv",
            "clusters.tsv",
            "projects.tsv",
            "HiMOHub_atlas.sqlite",
        ]
    ]
    + [
        "report/" + p
        for p in [
            "HiMOHub_atlas_inventory.xlsx",
            "Atlas_global.pdf",
            "Atlas_global.png",
            "Atlas_global_panels.tsv",
            "Atlas_global_lineages.tsv",
            "Atlas_global_main.pdf",
            "Atlas_global_main.png",
            "figure_checks.txt",
            "atlas_figure_methods.md",
        ]
    ]
    + [
        "names/" + p
        for p in [
            "marker_support.tsv",
            "cluster_support.tsv",
            "state_support.tsv",
            "lineage_review.tsv",
            "evidence.tsv",
            "sensitivity.tsv",
        ]
    ]
)
files += [
    "release/analysis_counts.json",
    "release/open_atlas.py",
    "release/figure_selection.py",
    "report/Atlas_inclusion.tsv",
    "report/Atlas_subtypes_named.pdf",
    "report/Atlas_subtypes_named_key.tsv",
    "report/HiMOHub_QC_annotation_audit.xlsx",
    "report/GSE118257_mt_review.tsv.gz",
]
assert {row["view"]: int(row["n"]) for row in read("report/Atlas_inclusion.tsv")} == {
    "global": 23031807,
    "named": 23031807,
}
for stem, nrows, nprofiles in [
    ("Atlas_subtypes", 258, 23031807),
    ("Atlas_subtypes_named", 258, 23031807),
]:
    rows = list(read("report/" + stem + "_key.tsv"))
    assert len(rows) == nrows and sum(int(x["count"]) for x in rows) == nprofiles
    assert all(not x["cluster"].endswith(".00") and x["lineage"] != "Other" for x in rows)
with zipfile.ZipFile(
    z / "HiMOHub_review.zip", "w", compression=zipfile.ZIP_DEFLATED, compresslevel=5
) as fp:
    for p in files:
        fp.write(p)
with zipfile.ZipFile(z / "HiMOHub_review.zip") as fp:
    assert fp.testzip() is None
print("bundle verified", len(files))
with open("report/SHA256SUMS", "w") as f:
    for p in files + [
        "report/HiMOHub_review.zip",
        "release/analysis_rows.npy",
        "report/Atlas_subtypes.pdf",
        "report/Atlas_subtypes_key.tsv",
    ]:
        with open(p, "rb") as src:
            print(hashlib.file_digest(src, "sha256").hexdigest(), p, file=f)
