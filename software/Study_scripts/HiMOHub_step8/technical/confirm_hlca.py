from overlap_hlca import *


def confirm():
    d = pd.read_pickle(".tmp/hlca.pkl")
    z = d[(d.study == "Kaminski_2020") & d.passqc].copy()
    (m,) = [x for x in u.values() if x["project"] == "GEO/GSE136831" and not x["exclude"]]
    source = next(f for f, x in mf.items() if x["name"] == "GSE136831_AllCells.cellBarcodes.txt.gz")
    with gzip.open(cache / source, "rt") as h:
        bars = pd.Index([x.strip() for x in h])
    q = pd.read_pickle(here.parent / "core/units" / m["unit"] / "obs.pkl")
    assert (
        bars.is_unique
        and not z.barcode.duplicated().any()
        and z.barcode.str.endswith("_adams").all()
    )
    bt = bars[q.row.values]
    chosen = bt.get_indexer(z.barcode.str.removesuffix("_adams"))
    ok = chosen >= 0
    z = z[ok].copy()
    chosen = chosen[ok]
    assert q.qc.values[chosen].all() and len(set(chosen)) == len(chosen)
    z["row"] = z.local.astype("i8")
    z["retained_unit"] = m["unit"]
    z["retained_row"] = chosen
    z["reason"] = "HLCA Kaminski_2020 _index without _adams = GSE136831 sample and barcode"
    z["study_donor"] = q.donor.astype(str).values[chosen]
    print(
        "shared post QC",
        len(z),
        "subjects",
        z.study_donor.nunique(),
        "samples",
        z["sample"].nunique(),
        "GSE-only",
        len(q) - len(z),
    )
    z = z[["unit", "row", "retained_unit", "retained_row", "reason"]]
    assert not z.duplicated(["unit", "row"]).any()
    z.to_csv(
        "confirmed_rows.tsv.gz",
        sep="\t",
        index=False,
        compression={"method": "gzip", "compresslevel": 1},
    )
    sz = z.groupby(["unit", "retained_unit", "reason"]).size().reset_index(name="shared")
    sz["file_id"] = sz.unit.map(lambda i: u[i]["file_id"])
    sz["retained_file_id"] = sz.retained_unit.map(lambda i: u[i]["file_id"])
    sz.to_csv("confirmed_pairs.tsv", sep="\t", index=False)


if __name__ == "__main__":
    confirm()
