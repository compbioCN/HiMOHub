"""Update the public project and clinical inventories; preserve archived baseline columns."""

import csv, json, os
from pathlib import Path

OUT = Path(__file__).resolve().parent
V = OUT.parent
ORIG = V.parent / "literature_search/arrays/release"
os.umask(0o077)


def load(path):
    return json.loads(path.read_bytes())


def table(p):
    with p.open(newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def save_tsv(path, rows):
    tmp = path.with_suffix(".tmp")
    with tmp.open("w", newline="") as f:
        w = csv.DictWriter(f, list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    tmp.replace(path)


CAT = load(V / "donors/catalog.json")
S = CAT["status"]
STUDIES = load(ORIG / "studies.json")
struct = CAT["projects"]
for row in STUDIES:
    p = struct[str(row["id"])]
    assert p["project"] == row["project"]
    row.update(
        de=int(bool(p["models"])),
        abundance=int(bool(p["proportions"])),
        contrasts=len(p["contrasts"]),
        models=p["models"],
        gene_tests=p["genes"],
        abundance_tests=p["proportions"],
    )
assert len(STUDIES) == 260 and sum(p["profiles"] for p in STUDIES) == 23031807
assert all(
    sum(p[k] for p in STUDIES) == S[t]
    for k, t in [
        ("de", "gene_projects"),
        ("abundance", "proportion_projects"),
        ("contrasts", "comparisons"),
        ("models", "models"),
        ("gene_tests", "gene_tests"),
        ("abundance_tests", "proportion_tests"),
    ]
)
if __name__ == "__main__":
    save_tsv(OUT / "studies.tsv", STUDIES)
    (OUT / "studies.json").write_text(json.dumps(STUDIES, ensure_ascii=False))
    excluded = {
        "coverage46.xlsx",
        "HiMOHub31.xlsx",
        "methods.tsv",
        "studies.json",
        "studies.tsv",
        "coverage.tsv",
    }
    for src in ORIG.iterdir():
        if src.name in excluded:
            continue
        dst = OUT / src.name
        if not dst.exists():
            dst.symlink_to(os.path.relpath(src, OUT))
        assert dst.is_symlink() and dst.resolve() == src
    print(S)
