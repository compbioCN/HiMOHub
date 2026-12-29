"""Post-freeze evidence sidecar, without rewriting source matrices or metadata."""

from staging import *
import zipfile

src = {
    "GEO/GSE236099": "GSE236099-GPL16791 and GPL18573 series matrices, Sample_extract_protocol_ch1: thawed PBMCs loaded on 10x Chromium, Single-Cell 3 prime GEX (paired samples, some pooled).",
    "HCA/8d566d35-d8d3-4975-a351-be5e25e9b2ea": "nasalMucosaLifespan_metadata_23-01-2023.xlsx, Library preparation protocol: loaded cells for scRNAseq with 10x Chromium Single Cell 3 prime v3. Pooled replicates.",
    "HCA/5a54c617-0eed-486e-8c1a-8a8041fc1729": "LungTransplantationCOVID-19_metadata_09-06-2023.xlsx, Library preparation protocol: sorted, pelleted cells resuspended for single cell 10x 3 prime v3.",
    "HCA/7f351a4c-d24c-4fcd-9040-f79071b097d0": "HCA aliases GSE138669, PRJNA576702 in hca_records.tsv. GSE138669 summary in geo_projects.tsv reports single cell RNA-sequencing of SSc skin. 22 GSMs match this study, PMID 34042322.",
}
with zipfile.ZipFile(
    os.environ.get("HIMOHUB_REGISTRY_ZIP") or next(project_root.glob("HiMOHub_60*.zip"))
) as z:
    a = next(z.read(k) for k in z.namelist() if k.endswith("/hca_records.tsv"))
    b = next(z.read(k) for k in z.namelist() if k.endswith("/geo_projects.tsv"))
    assert any(b"7f351a4c" in x and b"GSE138669" in x for x in a.splitlines())
    assert any(
        x.startswith(b"GSE138669\t") and b"single cell RNA-sequencing" in x for x in b.splitlines()
    )
v = []
n = Counter()
for r in sorted(Path("units").glob("*/READY")):
    d = json.loads((r.parent / "meta.json").read_text())
    p = d["project"]
    if d["mode"] != "unknown":
        continue
    v.append(dict(file_id=d["file_id"], mode="cell", basis=src[p]))
    n[p] += d["n_obs"]
assert len(v) == 57 and sum(n.values()) == 126861
save("resolved_mode.tsv", v)
print(n)
