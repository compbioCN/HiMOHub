from design import *

z = []
for k in "A435 A436 A747 A748 A957 B22 B55 B56 B57 B78".split():
    d = a if k[0] == "A" else b
    r = data[k]
    for u in d.execute(
        "select feature,gene,effect,se,lo,hi,p,fdr from measurement where id=?", [r["id"]]
    ):
        if u["gene"] not in targets:
            continue
        z.append(
            dict(
                model=k,
                project=r["project"],
                disease_id=r["disease_id"],
                tissue=r["tissue"],
                modality=r["modality"],
                scale=r["scale"],
                contrast=r["contrast"],
                role="paired_protein" if k in ["A435", "A436"] else "outcome_strata",
                **dict(u),
                direction=candidates.get(u["gene"], ""),
            )
        )
out("other_marker_tests.tsv", z)
print(
    collections.Counter(s["model"] for s in z),
    [(s["model"], s["gene"], s["effect"]) for s in z if s["direction"] != "" and s["fdr"] < 0.05][
        :25
    ],
)
