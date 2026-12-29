from base import *
import shutil

m = F / "methyl"
old = list(rows(m / "summary.tsv"))
valid = {x["contrast"] for x in old}
ds = [r for r in rows(m / "design.tsv") if r["contrast"] in valid]
x = [r for r in rows(m / "extract.tsv") if r["file_id"] in {d["file_id"] for d in ds}]
p = Path("bulk/sources/GSE156669_series_matrix.txt.gz")
q = Path(os.environ["SC_CACHE"]) / p.name
shutil.copyfile(p, q)
with gzip.open(q, "rt") as f:
    for a in csv.reader(f, delimiter="\t"):
        if not a:
            continue
        if a[0] == "!Sample_geo_accession":
            s = a[1:]
        if a[0] == "!Sample_title":
            t = a[1:]
        if a[0] == "!series_matrix_table_begin":
            break
assert len(s) == 12 and sum("OSF:" in j for j in t) == 7
sha = hashlib.file_digest(q.open("rb"), "sha256").hexdigest()
x.append(dict(file_id=sha, project="GEO/GSE156669", name=p.name, probes="", sha256=sha))
for sm, v in zip(s, t):
    assert "OSF:" in v or "normal buccal mucosa" in v
    ds.append(dict.fromkeys(ds[0], ""))
    ds[-1].update(
        contrast="GSE156669_GPL13534",
        project="GSE156669",
        file_id=sha,
        disease_id="08.07",
        tissue="buccal mucosa",
        scale="beta",
        sample=sm,
        arm=int("OSF:" in v),
        case_label="oral submucous fibrosis",
        ref_label="normal buccal mucosa",
    )
write("methyl/design.tsv", ds)
write("methyl/inputs.tsv", x)
