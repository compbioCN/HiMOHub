"""Quantitative checks on selected paired columns. No gene filtering or subject removal."""

from pathlib import Path
from collections import Counter, defaultdict
import csv, gzip, hashlib
import numpy as np

t = Path(__file__).resolve().parents[1] / "tables"


def read(n):
    with (t / (n + ".tsv")).open(newline="") as f:
        yield from csv.DictReader(f, delimiter="\t")


def write(n, fields, rows):
    with (t / (n + ".tsv")).open("w") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(fields.split())
        w.writerows(rows)


v = defaultdict(list)
for x in read("paired_visits"):
    v[x["file_id"]].append(x)
m = {x["file_id"]: x for x in read("manifest") if x["file_id"] in v}
summ = []
out = []
for k, src in sorted(m.items()):
    rows = v[k]
    project = rows[0]["project"]
    name = src["name"]
    path = src["path"]
    idx = [int(x["data_col_1based"]) - 1 for x in rows]
    assert len(set(idx)) == len(idx)
    features = Counter()
    chunks = []
    batch = []
    with (gzip.open if path.endswith(".gz") else open)(
        path, "rt", newline="", encoding="utf-8-sig"
    ) as fp:
        rd = csv.reader(fp, delimiter="\t")
        if "series_matrix" in name:
            for a in rd:
                if a and a[0] == "!series_matrix_table_begin":
                    break
        header = next(rd)
        if project.startswith("ArrayExpress/"):
            header.insert(0, "")
        assert all(header[pos] == r["matrix_column"] for r, pos in zip(rows, idx))
        for a in rd:
            if a and a[0] == "!series_matrix_table_end":
                break
            if not a:
                continue
            assert len(a) == len(header)
            features[a[0].strip()] += 1
            batch.append(
                [
                    a[j] if a[j].lower() not in ("na", "n/a", "", "null", "nan") else "nan"
                    for j in idx
                ]
            )
            if len(batch) == 1500:
                chunks.append(np.asarray(batch, dtype="<f8"))
                batch = []
    if batch:
        chunks.append(np.asarray(batch, dtype="<f8"))
    x = np.asfortranarray(np.concatenate(chunks))
    del chunks
    n, p = x.shape
    fingerprints = [hashlib.sha256(x[:, i].tobytes()).hexdigest() for i in range(p)]
    copies = Counter(fingerprints)
    counter = Counter()
    totals = []
    for i, r in enumerate(rows):
        z = x[:, i]
        z = z[np.isfinite(z)]
        flags = []
        miss = n - len(z)
        neg = int(sum(z < 0))
        pos = int(sum(z > 0))
        frac = int(sum(np.abs(z - np.rint(z)) > 1e-7))
        if miss:
            flags.append("nonfinite")
        if not len(z) or np.min(z) == np.max(z):
            flags.append("constant")
        if copies[fingerprints[i]] > 1:
            flags.append("identical_vector")
        if frac and "count" in name.lower():
            flags.append("fractional_counts")
        counter.update(flags)
        counter["missing_values"] += miss
        counter["negative_values"] += neg
        counter["fractional_values"] += frac
        s = float(z.sum())
        totals.append(s)
        q = np.quantile(z, [0, 0.5, 0.99, 1]) if len(z) else [""] * 4
        out.append(
            [
                k,
                project,
                r["sample_id"],
                r["data_col_1based"],
                n,
                miss,
                neg,
                pos,
                frac,
                s,
                *q,
                fingerprints[i],
                "|".join(flags),
            ]
        )
    row = [
        k,
        project,
        name,
        rows[0]["tissue"],
        p,
        n,
        len(features),
        sum(c > 1 for c in features.values()),
        features[""],
        counter["missing_values"],
        counter["negative_values"],
        counter["fractional_values"],
        counter["fractional_counts"],
        counter["constant"],
        counter["identical_vector"],
        float(np.median(totals)),
    ]
    summ.append(row)
    print(row[1:], flush=True)
assert len(out) == sum(len(a) for a in v.values())
write(
    "pilot_matrix_qc",
    "file_id project name tissue n_columns n_features n_unique_ids n_duplicate_ids n_empty_ids n_nonfinite n_negative n_noninteger n_fractional_count_columns n_constant_columns n_identical_columns median_column_sum",
    summ,
)
write(
    "pilot_column_qc",
    "file_id project sample_id data_col_1based n_features n_nonfinite n_negative n_positive n_noninteger column_sum minimum median q99 maximum numeric_sha256 qc_flags",
    out,
)
