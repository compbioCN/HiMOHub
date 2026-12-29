"""Match gingival assay IDs by source evidence. Do not infer patient or clinical outcomes."""

from pathlib import Path
import numpy as np
import csv, gzip, re, hashlib, json, collections

R = Path(__file__).resolve().parents[1]
T = R / "tables"


def read(tab):
    with (gzip.open if tab.endswith(".gz") else open)(T / tab, "rt", newline="") as f:
        yield from csv.DictReader(f, delimiter="\t")


def write(tab, headers, out):
    with (T / (tab + ".tsv")).open("w") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(headers.split())
        w.writerows(out)


a, b, c = "GEO/GSE173078", "GEO/GSE173081", "GEO/GSE296447"
files = {r["name"]: r for r in read("manifest.tsv") if r["projects"] in (a, b, c)}
g = {p: {} for p in [a, b, c]}
for r in read("geo_samples.tsv.gz"):
    p = r["project"]
    if p not in g:
        continue
    code = r["title_code_candidate"]
    assert code
    if p == c:
        code = (code, r["title"].split(", ")[-1])
    assert code not in g[p]
    g[p][code] = r
assert g[a].keys() == g[b].keys() and len(g[a]) == 36
rna = files["GSE173078_rnaseq_raw_counts.txt.gz"]
met = files["GSE173081_series_matrix.txt.gz"]
summary = []


def matrix(x, kind):
    with gzip.open(x["path"], "rt") as fp:
        if kind == "methylation":
            for l in fp:
                if l.startswith("!series_matrix_table_begin"):
                    break
        rd = csv.reader(fp, delimiter="\t")
        h = next(rd)
        if kind == "methylation":
            h = h[1:]
        assert len(h) == len(set(h)) == 36
        rows = miss = neg = gt1 = frac = 0
        mn = float("inf")
        mx = -mn
        batch = []
        features = set()

        def check():
            nonlocal rows, miss, neg, gt1, frac, mn, mx
            if not batch:
                return
            d = np.asarray(batch, dtype="f8")
            rows += len(batch)
            batch.clear()
            v = d[np.isfinite(d)]
            miss += d.size - v.size
            if v.size:
                neg += int(np.count_nonzero(v < 0))
                gt1 += int(np.count_nonzero(v > 1))
                mn = min(mn, float(np.min(v)))
                mx = max(mx, float(np.max(v)))
                frac += int(np.count_nonzero(abs(v - np.rint(v)) > 1e-7))

        for z in rd:
            if not z:
                continue
            if z[0] == "!series_matrix_table_end":
                break
            assert len(z) == 37
            features.add(z[0])
            batch.append([q if q not in ("NA", "", "null", "NaN", "N/A") else "nan" for q in z[1:]])
            if len(batch) >= 2000:
                check()
        check()
        summary.append(
            [
                x["file_id"],
                x["projects"],
                kind,
                len(h),
                rows,
                len(features),
                miss,
                mn,
                mx,
                neg,
                gt1,
                frac,
            ]
        )
        print(summary[-1][1:], flush=True)
        return {v: i for i, v in enumerate(h, 2)}


rcols = matrix(rna, "RNA")
mcols = matrix(met, "methylation")
out = []


def get(r):
    return dict(q.split(": ", 1) for q in json.loads(r["characteristics_json"]) if ": " in q)


for code in sorted(g[a]):
    x = g[a][code]
    y = g[b][code]
    u, v = get(x), get(y)
    flags = [
        k
        for k in ("phenotype", "tissue", "Sex", "race/ethnicity", "batch")
        if not u.get(k) or u.get(k) != v.get(k)
    ]
    if abs(float(u["age"]) - float(v["age"])) > 1:
        flags.append("age")
    assert x["group_label"] == y["group_label"] and x["disease_id"] == y["disease_id"]
    assert x["sample_id"] + "_rnaseq_raw_counts_" + code + ".txt.gz" in files
    assert y["sample_id"] + "_methylation_levels_" + code + ".txt.gz" in files
    out.append(
        [
            code,
            u["phenotype"],
            x["disease_id"],
            u.get("batch"),
            x["sample_id"],
            y["sample_id"],
            rna["file_id"],
            met["file_id"],
            rcols[code],
            mcols[y["sample_id"]],
            "metadata_match" if not flags else "review",
            "|".join(flags),
        ]
    )
print(collections.Counter((o[1], o[-2], o[-1]) for o in out), flush=True)
assert len(out) == len(rcols) == len(mcols)
write(
    "oral_assay_links",
    "specimen_code phenotype disease_id batch rna_gsm methyl_gsm rna_file methyl_file rna_col_1based methyl_col_1based status conflict",
    out,
)
write(
    "oral_matrix_qc",
    "file_id project kind n_columns n_rows n_unique_ids n_nonfinite minimum maximum n_negative n_above_one n_noninteger",
    summary,
)


def barcodes(sid, channel):
    (p,) = [
        x
        for name, x in files.items()
        if name.startswith(sid + "_") and name.endswith("_" + channel + "_barcodes.tsv.gz")
    ]
    (matrix,) = [
        x
        for name, x in files.items()
        if name.startswith(sid + "_") and name.endswith("_" + channel + "_matrix.mtx.gz")
    ]
    with gzip.open(p["path"], "rb") as f:
        digest = hashlib.file_digest(f, "sha256").hexdigest()
    return matrix["file_id"], p["file_id"], digest


cit = []
for code in sorted(set(k[0] for k in g[c])):
    x = g[c][code, "ADT"]["sample_id"]
    y = g[c][code, "GEX"]["sample_id"]
    i, j, h = barcodes(x, "ADT")
    l, m, r = barcodes(y, "mRNA")
    cit.append([c, code, x, y, i, l, j, m, h, r, "same_order" if h == r else "review"])
write(
    "oral_cite_links",
    "project specimen_code adt_gsm rna_gsm adt_file rna_file adt_barcode_file rna_barcode_file adt_barcode_sha256 rna_barcode_sha256 status",
    cit,
)
print(collections.Counter(r[-1] for r in cit))
