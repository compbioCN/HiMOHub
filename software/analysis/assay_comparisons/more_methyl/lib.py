import os, csv, gzip, json, re, hashlib, sys
from collections import Counter, defaultdict
from pathlib import Path

cache = Path(os.environ["SC_CACHE"])
cache.mkdir(exist_ok=True)


def read(n):
    with (gzip.open if n.endswith("gz") else open)(n, "rt") as f:
        yield from csv.DictReader(f, delimiter="\t")


def write(n, h, a):
    with open(n, "w") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(h.split())
        w.writerows(a)


manifest = {r["file_id"]: r for r in read("../../source_registry/tables/manifest.tsv")}
prior = {z["project"] for z in read("../methyl/summary.tsv")}
samples = defaultdict(list)
for r in read("../../study_harmonization/inventory/methyl_sample_fields.tsv.gz"):
    if (
        r["platform"] in ("GPL13534", "GPL21145", "GPL23976", "GPL33022")
        and r["project"].split("/")[-1] not in prior
    ):
        samples[r["file_id"]].append(r)
index = {a[0]["project"][4:]: a for a in samples.values()}
if __name__ == "__main__":
    print(len(index))
    for k, a in sorted(samples.items(), key=lambda x: -int(manifest[x[0]]["expected_bytes"])):
        r = a[0]
        mb = int(manifest[k]["expected_bytes"]) // 1000000
        print(
            r["project"][4:],
            r["platform"][3:],
            r["disease_id"],
            len(a),
            mb,
            Counter(x["disease_raw"] for x in a).most_common(3).__repr__()[:70],
            r["tissue"][:15],
        )


def meta(r):
    return dict(s.split(": ", 1) for s in json.loads(r["characteristics_json"]) if ": " in s)


def lst(x):
    return index["GSE" + str(x)]
