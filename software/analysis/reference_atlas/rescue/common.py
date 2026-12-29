from pathlib import Path
import gzip, csv, os, sys, hashlib, json, re, collections
from collections import defaultdict, Counter

base = Path(__file__).resolve().parent
os.chdir(base)
project_root = (
    Path(os.environ.get("HIMOHUB_PROJECT_ROOT") or base.parents[1]).expanduser().resolve()
)
inv = project_root / "cohort_inventory/inventory"


def rows(f):
    with (gzip.open if str(f).endswith(".gz") else open)(f, "rt") as h:
        yield from csv.DictReader(h, delimiter="\t")


def save(f, L):
    L = list(L)
    with (gzip.open if str(f).endswith(".gz") else open)(f, "wt") as h:
        w = csv.DictWriter(h, list(L[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(L)


proj = {
    r["project"]: r
    for r in rows(inv / "projects.tsv")
    if r["level"] in ("source_only", "matrix_structure") and r["scope"] == "RNA"
}
files = {
    r["file_id"]: r
    for r in rows(inv / "files.tsv.gz")
    if set(r["project"].split("|")) & proj.keys()
}
manifest = {
    r["file_id"]: r
    for r in rows(project_root / "source_registry/tables/manifest.tsv")
    if r["file_id"] in files
}
preview = {r["file_id"]: r for r in rows(inv / "table_preview.tsv")}
profiles = defaultdict(list)
for fid, r in files.items():
    for p in set(r["project"].split("|")) & proj.keys():
        profiles[p].append(fid)
if __name__ == "__main__":
    print(len(proj), len(files), sum(int(x["bytes"]) for x in files.values()) / 1e9)
    for p, y in sorted(profiles.items()):
        v = sorted(y, key=lambda k: -int(files[k]["bytes"]))
        a = files[v[0]]
        print(
            p[:30],
            len(v),
            str(round(sum(int(files[t]["bytes"]) for t in v) / 1e6)),
            a["format"],
            a["name"][:65],
            proj[p]["species"][:10],
            sep="\t",
        )
