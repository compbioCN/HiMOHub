from lib48 import *

p = W / "portal"
base = R / "HiMOHub_step44/counts"
paper = table(base / "paper.tsv")
reg = {r["project"]: r for r in table(E / "coverage.tsv") if r["assay"] == "DNA methylation"}
for x in sorted({r["gse"] for r in table("methyl/materials.tsv")}):
    r = reg["GEO/" + x]
    paper.append(
        dict(
            assay="DNA methylation",
            project="GEO/" + x,
            registration=r["registration"],
            registered_assay="DNA methylation",
            match="对应登记",
            evidence="Supplementary Fig. 34 / Supplementary Table 7 · Promoter methylation",
            source_url="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=" + x,
        )
    )
assert len(paper) == 624 and len(set(r["project"] for r in paper)) == 621
save(p / "paper.tsv", paper)


def revise(seq):
    for r in seq:
        if r["assay"] == "DNA methylation":
            r["paper"] = 65
    return seq


save(p / "summary.tsv", revise(table(base / "summary.tsv")))
t = read(base / "audit44.json")
t["totals"].update(paper=624, paper_projects=621)
revise(t["assays"])
dump(p / "audit44.json", t)
