from service_sp31 import *
from collections import defaultdict, Counter


def reason(k):
    if k.startswith("HCA/50db"):
        return ("Mirror", "Four UA_HUTER_sp sections are represented in E-MTAB-14058.")
    if k.startswith("HCA/6137"):
        return ("Mirror", "The GSM IDs and barcode maps overlap GSE206621.")
    if k.startswith("专题资源/Zenodo"):
        return (
            "Loupe only",
            "The three Visium archives contain proprietary .cloupe files. No verified spot matrix and coordinate export is available.",
        )
    if k == "GEO/GSE208747":
        return (
            "Unpaired",
            "Visium alignment JSON and separate GeoMx DCC files lack a shared spot-level expression matrix.",
        )
    if k == "GEO/GSE310110":
        return ("Dissociated", "GEM and Cell Ranger matrices have no matched tissue coordinates.")
    if (
        k == "ArrayExpress/E-MTAB-15134"
        or k.split("/")[-1][3:]
        in "182825 237120 255312 263897 263909 264094 273227 281805 292993 294009".split()
    ):
        return (
            "GeoMx",
            "DCC files describe assay wells and segments. No verified x/y placement on a section was recovered.",
        )
    return (
        "Aggregate tables",
        "Expression tables or spreadsheets lack a verified gene-by-position to physical-coordinate match in the indexed files.",
    )


install()
samples = defaultdict(list)
for k, s in old.META.items():
    samples[s["project"]].append(s)
rows = list(csv.DictReader((H.parent / "spatial30/spatial_registry.tsv").open(), delimiter="\t"))
matrices = defaultdict(list)
if (H / "matrix_status.tsv").exists():
    for t in csv.DictReader((H / "matrix_status.tsv").open(), delimiter="\t"):
        matrices[t["project"]].append(t["key"])
for r in rows:
    k = r["project"]
    r["matrix_ids"] = ",".join(matrices[k])
    if k in samples:
        g = samples[k]
        r.update(
            status="Mapped",
            regions=len(g),
            positions=sum(t["n"] for t in g),
            position_type=g[0]["unit"],
            reason="",
        )
        if k == "BioImage Archive/S-BIAD3788":
            r["reason"] = (
                "Xenium spatial RNA only. Companion staining annotations do not supply a registered protein intensity matrix."
            )
        if k == "GEO/GSE210037":
            r["reason"] = (
                "Standard 6.5 mm Visium lattice recovered from exact barcode matches. Counts and detected features match each position. No image registration."
            )
        if k == "GEO/GSE277348":
            r["reason"] = (
                "Two composite samples. 11 mm lattice inferred by exact barcode matches. No image registration."
            )
    else:
        r["status"], r["reason"] = reason(k)
for export, v in [
    ("spatial_registry.tsv", rows),
    ("missing_spatial.tsv", [r for r in rows if r["status"] != "Mapped"]),
]:
    with (H / export).open("w") as f:
        w = csv.DictWriter(f, delimiter="\t", fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(v)
print(Counter(r["status"] for r in rows))
