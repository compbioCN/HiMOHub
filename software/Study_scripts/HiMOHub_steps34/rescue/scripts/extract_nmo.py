import csv, gzip, collections
from inspect_data import *

p = pathlib.Path("sources/41467_2020_16625_MOESM11_ESM.xlsx")
s = wb(p).worksheets[0]
assert s.title == "RNA-seq read count Fig. 1A-E"
t = s.values
tt, ab, sid = next(t), next(t), next(t)
keys = list(zip(sid[1:], tt[1:], ab[1:]))
print(
    len(set(sid[1:])), collections.Counter((x[2], x[1]) for x in keys), collections.Counter(ab[1:])
)
assert len(set(sid[1:])) == 56
with open("nmo_samples.tsv", "w") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(["col", "sample_id", "source_treatment", "antibody"])
    for i, k in enumerate(keys, 2):
        w.writerow([i] + list(k))
with gzip.open("work/counts.tsv.gz", "wt", compresslevel=1) as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(sid)
    ids = set()
    bad = []
    for i, row in enumerate(t, 4):
        if (
            not row[0]
            or not row[0].startswith("ENSG")
            or not all(
                isinstance(x, (int, float)) and x >= 0 and float(x).is_integer() for x in row[1:]
            )
        ):
            bad.append((i, row[:5]))
            continue
        assert row[0] not in ids
        ids.add(row[0])
        w.writerow(row)
    print(len(ids), len(bad), bad[:15])
