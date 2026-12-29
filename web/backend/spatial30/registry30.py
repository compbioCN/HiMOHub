"""Track differences between registry assays and mapped project identifiers."""

from spatial_service30 import *
from collections import defaultdict

reg = read(H.parents[1] / "cellular_landscape/portal/explorer/registry.json")["rows"]
projects = {p["project"]: p for p in catalog()["projects"]}
notes = {
    "HCA/50db": "The four UA_HUTER_sp IDs match the four E-MTAB-14058 archives.",
    "HCA/6137": "The barcodes and GSM IDs overlap GSE206621.",
    "GEO/GSE310110": "Cell Ranger and GEM preparation describe dissociated material. No matched positions.",
    "GEO/GSE277348": "The available matrix is missing its matched Visium array positions.",
    "GEO/GSE208747": "JSON regions without an aligned feature matrix.",
    "GEO/GSE210037": "Bulk sample matrix and sample metadata. No matched spatial positions.",
    "GEO/GSE228953": "RNA count tables without section coordinates.",
    "GEO/GSE276193": "Per-sample expression tables without matched coordinates.",
    "GEO/GSE331382": "Gene quantification without matched positions.",
    "BioImage Archive": "Imaging and segmentation files without an indexed expression-to-position join.",
    "专题资源/Zenodo": "No matched count and coordinate tables were indexed from this archive.",
}
by = defaultdict(list)
for r in reg:
    if r["assay"].startswith("Spatial"):
        by[r["project"]].append(r["assay"])
assert set(projects) <= set(by)
with (H / "spatial_registry.tsv").open("w") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(
        ["project", "registry_assay", "status", "regions", "positions", "position_type", "reason"]
    )
    for k, v in sorted(by.items()):
        a = projects.get(k)
        if a:
            w.writerow([k, " | ".join(v), "Mapped", a["samples"], a["n"], a["unit"], ""])
            continue
        reason = next(
            (t for s, t in notes.items() if k.startswith(s)),
            "Region-level or aggregate records. No verified matrix-to-coordinate join in this release.",
        )
        w.writerow(
            [
                k,
                " | ".join(v),
                "Overlap" if k.startswith(("HCA/50db", "HCA/6137")) else "Registry only",
                0,
                0,
                "",
                reason,
            ]
        )
