import re
from extract import *
from common import save, union

x = list(read("index.tsv"))
idx = key("index.tsv", "file_id")
fq = key("../inventory/library_score_qc.tsv")
detail = key("../inventory/files.tsv.gz")
assert len(x) == len(idx) == len(fq) == 1445 and set(idx) == set(fq)
assert all(r["scope"] == "RNA" for z in x for r in [pk[k] for k in z["project"].split("|")])
rows = []
for z in x:
    f = z["file_id"]
    g = fq[f]
    members = z["project"].split("|")
    for a in members:
        rows.append(
            dict(
                file_id=f,
                project=a,
                link_count=len(members),
                block=pk[a]["block"],
                registered=pk[a]["registered"],
                level=pk[a]["level"],
                n_programs=g["n_programs"],
                gsm_in_name=(re.search("GSM[0-9]+", z["name"]) or [""])[0],
                barcode_file=z["barcode_file"],
                gene_file=detail[f]["gene_file"],
            )
        )
save("file_projects.tsv", rows)
agg = []
for mode in ["all", "library_qc", "description", "scored"]:
    sub = [
        v
        for v in rows
        if mode in ("all", v["level"]) or mode == "scored" and int(v["n_programs"]) > 0
    ]
    files = {v["file_id"] for v in sub}
    agg.append(
        dict(
            level=mode,
            projects=len({v["project"] for v in sub}),
            files=len(files),
            shared_files=len({v["file_id"] for v in sub if v["link_count"] > 1}),
            records=sum(int(idx[f]["retained"]) for f in files),
            program_scores=sum(int(fq[f]["n_programs"]) for f in files),
            project_strings=len({idx[f]["project"] for f in files}),
        )
    )
save("scopes.tsv", agg)
d = []
for z in read("../inventory/diseases.tsv"):
    did = z["disease_id"]
    pre = dict(
        disease_id=did,
        disease=z["disease"],
        registered=z["registered"],
        modeled_actual=z["modeled_actual"],
    )
    for label in ["library_qc", "description"]:
        v = [t for t in rows if t["level"] == label and did in t["registered"].split("|")]
        fs = {q["file_id"] for q in v}
        pre.update(
            {
                label + "_projects": len({q["project"] for q in v}),
                label + "_files": len(fs),
                label + "_barcodes": sum(int(idx[f]["retained"]) for f in fs),
            }
        )
    d.append(pre)
save("disease_links.tsv", d)
print(agg)
assert (
    sum(int(x["retained"]) for x in idx.values()) == 8134500
    and sum(v["records"] for v in agg[1:3]) == 8134500
)
