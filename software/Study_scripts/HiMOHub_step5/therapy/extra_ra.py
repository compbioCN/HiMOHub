"""Stratify the pooled synovial-fluid comparisons by the published treatment assignments."""

from stats import *

stats0 = []
rr = []
for k in indexes("A", [476, 477, 478, 479, 480]):
    r = meta(k)
    v, _, i, j = raw[k]
    code = [members[k][a]["label"] for a in i]
    assert code == [members[k][a]["label"] for a in j]
    for drug in ["Adalimumab", "Tofacitinib"]:
        idx = np.array(code) == drug
        stats0.append(
            dict(
                model=k,
                project=r["project"],
                lineage=r["lineage"],
                drug=drug,
                background="MTX",
                time="month 1",
                n=idx.sum(),
                test=int(idx.sum() >= 3),
                source="https://pmc.ncbi.nlm.nih.gov/articles/PMC12152119/",
            )
        )
        if idx.sum() < 3:
            continue
        for f in program_names:
            if f in v:
                x = (v[f][i] - v[f][j])[idx]
                rr.append(dict(**stats0[-1], program=f, **test(x), **signs(x)))
adj(rr, n=sum(x["test"] for x in stats0) * len(program_names))
out("extra_ra_strata.tsv", stats0)
out("extra_ra_programs.tsv", rr)
print(
    len(rr),
    [(t["model"], t["program"], t["effect"], t["q"]) for t in rr if t["q"] != "" and t["q"] < 0.05],
)
