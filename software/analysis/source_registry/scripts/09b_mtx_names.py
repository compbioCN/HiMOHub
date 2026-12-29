"""Rescue same-GSM and documented source-specific names. Require unambiguous exact partners."""

from pathlib import Path
import re, csv, gzip, collections, os

t = Path(__file__).resolve().parents[1] / "tables"


def read(n):
    with (t / (n + ".tsv")).open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


m = {r["file_id"]: r for r in read("manifest")}
rows = read("mtx_qc")
assert len(rows) == sum(x["name"].lower().removesuffix(".gz").endswith(".mtx") for x in m.values())
proj = collections.defaultdict(dict)
for k, x in m.items():
    for p in x["projects"].split("|"):
        proj[p].setdefault(x["name"].removesuffix(".gz"), []).append(k)


def one(names, d):
    matches = {j for name in names for j in d.get(name, [])}
    return next(iter(matches)) if len(matches) == 1 else ""


def number(k):
    z = m[k]
    name = z["name"]
    spec = set()
    with (gzip.open if name.endswith(".gz") else open)(z["path"], "rb") as f:
        if "_metadata.csv." in name or "AllCells.GeneIDs" in name:
            next(f)
        n = 0
        for line in f:
            if not line.strip():
                continue
            if n < 500:
                if b"ENSG0" in line:
                    spec.add("human")
                if b"ENSMUSG" in line:
                    spec.add("mouse")
            n += 1
    return n, "|".join(sorted(spec))


for r in rows:
    r.setdefault("partner_rule", "standard_prefix")
    if r["check_result"] != "inspect_partner_names":
        continue
    x = m[r["file_id"]]
    p = x["projects"].split("|")[0]
    d = proj[p]
    stem = x["name"].removesuffix(".gz").removesuffix(".mtx")
    b = f = ""
    rule = "unresolved"
    if g := re.match(r"^(GSM[0-9]+)_", stem):
        opts = [v for v in d if v.startswith(g[0])]
        b = one([v for v in opts if re.search(r"_(barcodes.*\.tsv|cell_metadata\.csv)$", v)], d)
        f = one(
            [
                v
                for v in opts
                if re.search(r"_((features|genes)\.tsv|peaks\.bed|gene_metadata\.csv)$", v)
            ],
            d,
        )
        rule = "same_GSM"
    elif p == "GEO/GSE162335":
        b = one(["GSE162335_SingleCellBarcodes.tsv"], d)
        f = one(["GSE162335_SingleCellGenes.tsv"], d)
        rule = "single_cell_source_names"
    elif p == "GEO/GSE136831":
        b = one(["GSE136831_AllCells.cellBarcodes.txt"], d)
        f = one(["GSE136831_AllCells.GeneIDs.txt"], d)
        rule = "allcells_header_removed"
    elif p.startswith("HCA/cd61771b-"):
        pref = stem.removeprefix("gene_sorted-").removesuffix(".matrix")
        b = one([pref + ".barcodes2.tsv"], d)
        f = one([pref + ".genes.tsv"], d)
        rule = "source_prefix"
    elif p.startswith("HCA/cae461de-"):
        pref = stem.removesuffix(".matrix").removesuffix(".raw")
        b = one([pref + ".barcodes.tsv"], d)
        f = one([pref + ".features.tsv"], d)
        rule = "scp_prefix"
    b = r["barcode_file"] or b
    f = r["feature_file"] or f
    if not b or not f:
        r["partner_rule"] = "unresolved"
        continue
    bn = int(r["barcode_rows"]) if r["barcode_rows"] else number(b)[0]
    fn, spec = number(f) if not r["feature_rows"] else (int(r["feature_rows"]), r["reference_hint"])
    dims = (int(r["matrix_rows"]), int(r["matrix_cols"]))
    status = (
        "dimensions_match"
        if dims == (fn, bn)
        else ("transposed_check" if dims == (bn, fn) else "inspect_dimensions")
    )
    r.update(
        barcode_file=b,
        feature_file=f,
        barcode_rows=bn,
        feature_rows=fn,
        reference_hint=spec,
        partner_rule=rule,
        check_result=status,
    )
    if "peaks.bed" in m[f]["name"]:
        r["feature_type"] = "ATAC peaks"
tmp = t / "mtx_qc.new"
with tmp.open("w") as out:
    w = csv.DictWriter(out, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
os.replace(tmp, t / "mtx_qc.tsv")
print(collections.Counter((r["check_result"], r["partner_rule"]) for r in rows))
