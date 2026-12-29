import csv, hashlib, pathlib

for r in csv.DictReader(open("sources.tsv"), delimiter="\t"):
    p = pathlib.Path("sources") / r["filename"]
    assert (
        int(r["bytes"]) == p.stat().st_size
        and hashlib.sha256(p.read_bytes()).hexdigest() == r["sha256"]
    ), p
    print("OK", p)
