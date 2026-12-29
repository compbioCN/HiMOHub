"""Read only series-level metadata from archived GEO series matrix headers."""

import csv, gzip, json, re
from pathlib import Path
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor

base = Path(__file__).resolve().parent
tables = base.parents[1] / "source_registry/tables"


def read(f):
    with f.open() as text:
        yield from csv.DictReader(text, delimiter="\t")


files = {v["file_id"]: v["path"] for v in read(tables / "manifest.tsv")}


def collect(t):
    h = defaultdict(list)
    with gzip.open(files[t["file_id"]], "rt", encoding="utf-8", errors="replace") as fp:
        for line in fp:
            if not line.startswith("!Series_"):
                break
            key, value = line.strip().split("\t", 1) if "\t" in line.strip() else ("", "")
            k = key[8:]
            if k not in [
                "geo_accession",
                "type",
                "overall_design",
                "summary",
                "pubmed_id",
                "platform_id",
                "relation",
                "title",
            ]:
                continue
            v = " ".join(value.strip('"').replace('""', '"').split())
            if v and v not in h[k]:
                h[k].append(v)
    assert h["geo_accession"] == [t["project"].split("/")[-1]], t["project"]
    return t["project"], dict(h)


sources = defaultdict(lambda: defaultdict(list))
with ThreadPoolExecutor(8) as ex:
    for p, d in ex.map(collect, read(tables / "geo_files.tsv")):
        for k, ls in d.items():
            for v in ls:
                if v not in sources[p][k]:
                    sources[p][k].append(v)
(base / "geo_series.json").write_text(json.dumps(sources, ensure_ascii=False))
print(len(sources))
