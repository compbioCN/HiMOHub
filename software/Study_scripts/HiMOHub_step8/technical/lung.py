from info import *
import numpy as np

f = next(f for f, x in rows.items() if x["project"] == "GEO/GSE136831")
r = rows[f]
p = r["project"]
d = here / "units" / f
m = next(
    f
    for f, x in mf.items()
    if x["name"] == "GSE136831_AllCells.Samples.CellType.MetadataTable.txt.gz"
)
b = next(f for f, x in mf.items() if x["name"] == "GSE136831_AllCells.cellBarcodes.txt.gz")


def apply():
    for z in (m, b):
        cp(z)
    with np.load(h7 / r["folder"] / r["path"]) as z:
        jj = z["source_column"]
        u = z["total_umi"]
        g = z["features"]
    assert len(jj) > 0
    kept = 0
    c = Counter()
    donors = set()
    tags = set()
    with (
        gzip.open(cache / m, "rt") as a,
        gzip.open(cache / b, "rt") as bar,
        gzip.open(d / "tmp_obs.tsv.gz", "wt", compresslevel=2) as h,
    ):
        h.write("row\tdonor\tarm\tlabel\ttissue\tmode\tcondition\n")
        for j, (s, x) in enumerate(zip(csv.DictReader(a, delimiter="\t"), bar, strict=True)):
            assert s["CellBarcode_Identity"] == x.strip()
            if kept < len(jj) and jj[kept] == j:
                if s["nUMI"] and s["nGene"]:
                    c[(int(s["nUMI"]) == u[kept], int(s["nGene"]) == g[kept])] += 1
                tag = s["Subclass_Cell_Identity"]
                cond = s["Disease_Identity"]
                assert cond in ("Control", "IPF", "COPD")
                donor = hashlib.sha256((p + "\t" + s["Subject_Identity"]).encode()).hexdigest()[:20]
                donors.add(donor)
                tags.add(tag)
                arm = "control" if cond == "Control" else "case"
                h.write(f"{j}\t{donor}\t{arm}\t{tag}\tlung\tcell\t{cond}\n")
                kept += 1
    print(len(donors), len(tags), kept, j + 1, c)
    assert kept == len(jj) and j + 1 == int(r["input_barcodes"])
    meta = json.loads((d / "meta.json").read_text())
    meta["method"].update(
        donor="",
        clinical_evidence="GSE136831 metadata, full barcode order verified",
        pooling="cohort with identified subjects",
        metadata_file=m,
        n_labeled=kept,
        subjects=len(donors),
        label_source="Subclass_Cell_Identity",
        barcode_file=b,
    )
    (d / "tmp_meta.json").write_text(json.dumps(meta, indent=1) + "\n")
    os.replace(d / "tmp_obs.tsv.gz", d / "obs.tsv.gz")
    os.replace(d / "tmp_meta.json", d / "meta.json")
    with open("changed.txt", "a") as h:
        print(f, file=h)


if __name__ == "__main__":
    apply()
