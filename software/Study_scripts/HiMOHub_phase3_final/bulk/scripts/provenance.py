from common import *

logs = []
for x in read("platforms.tsv"):
    g = x["platform"]
    annotation = x["source"].endswith(".annot.gz")
    root = f"https://ftp.ncbi.nlm.nih.gov/geo/platforms/{g[:-3] if len(g) > 6 else 'GPL'}nnn/{g}"
    x["url"] = root + (f"/annot/{g}.annot.gz" if annotation else f"/soft/{g}_family.soft.gz")
    x["digest_applies_to"] = "public gzip" if annotation else "extracted platform table gzip"
    x["shared_probe_key_source"] = {"GPL16686": "GPL17692", "GPL23159": "GPL23126"}.get(g, "")
    logs.append(x)
write("mapping_provenance.tsv", logs)
print("map sha256", digest("array_map.tsv.gz"))
print(
    "platforms represented",
    len({r["platform"] for r in read("contrasts.tsv") if r["assay"] == "array"}),
)
print("frozen panel sha256", digest(p2 / "design/frozen_panel.tsv"))
print("reference sha256", digest(p2 / "design/gene_reference.tsv"))
records = []
for g in (208303, 300310):
    for r in files(g):
        if "series_matrix" not in r["name"]:
            continue
        with gzip.open(path_for(r["file_id"]), "rt", errors="replace") as f:
            for l in f:
                if l.startswith("!Sample_data_processing") and re.search(
                    "gene-level counts|raw read counts", l.split("\t")[1], re.I
                ):
                    records.append(
                        dict(
                            project="GEO/GSE" + str(g),
                            metadata_id=r["file_id"],
                            field="Sample_data_processing",
                            text=l.split("\t")[1].strip('"'),
                        )
                    )
write("count_scale_sources.tsv", records)
