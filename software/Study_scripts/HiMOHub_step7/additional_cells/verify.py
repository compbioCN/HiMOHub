"""Verify all current NPZs and their file identities without reading clinical metadata."""

from pathlib import Path
import csv, hashlib, json, os

here = Path(__file__).resolve().parent
os.chdir(here)


def rows(p):
    with open(p) as h:
        return list(csv.DictReader(h, delimiter="\t"))


def sha(p):
    h = hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda: f.read(1048576), b""):
            h.update(b)
    return h.hexdigest()


a = rows("index.tsv")
b = rows("../expanded_cells/index.tsv")
c = rows("../cells/shards.tsv")
d = json.load(open("QA.json"))
assert list(a[0]) == list(b[0])
assert sha(Path("panel.tsv")) == d["panel_sha256"] == sha(Path("../cells/panel.tsv"))
assert len(a) == len(set(r["file_id"] for r in a)) == d["files"]
assert {r["file_id"] for r in a}.isdisjoint({r["file_id"] for r in b + c})
assert {r["path"] for r in a} == {str(f) for f in Path("shards").rglob("*.npz")}
for r in a:
    p = Path(r["path"])
    assert p.stat().st_size == int(r["bytes"]) and sha(p) == r["sha256"]
assert sum(int(r["retained"]) for r in a) == d["barcodes"]
print("SHA256 + manifest PASS", d["files"], d["barcodes"])
