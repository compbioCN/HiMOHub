from common import *

u = {
    f.parent.name: json.load(open(f.parent / "meta.json")) for f in (base / "units").glob("*/READY")
}
skip = {
    "GEO/GSE127136": "Mixed renal biopsies, blood monocytes and kidney cancer adjacent tissue. Do not pool these as normal kidney.",
    "GEO/GSE171741": "Albumin or vehicle exposure of isolated PBMCs ex vivo.",
    "GEO/GSE180697": "Pollen or diluent stimulation time course. Unstimulated baseline is mixed with stimulated time points.",
    "GEO/GSE185151": "Alveosphere co-culture of iAT2 and lung fibroblasts.",
    "GEO/GSE234592": "Human biopsy-derived immune cells exposed to CLF or vehicle ex vivo.",
}


def reason(m):
    p = m["project"]
    n = m["source_name"]
    if p == "GEO/GSE150672" and n.startswith("GSM"):
        return "Technical replicate PBMC protocol benchmarks. Keep the human skin biopsy matrix instead."
    if p == "GEO/GSE134520" and re.search("EGC|_IM", n):
        return "Gastric metaplasia or malignancy. Retain gastritis biopsies."
    return skip.get(p, "")


ex = {v["file_id"]: reason(v) for v in u.values() if reason(v)}
save("context_exclusions.tsv", [dict(file_id=k, reason=v) for k, v in sorted(ex.items())])
save(
    "units.tsv",
    [
        dict(
            unit_id=k,
            **{
                a: v.get(a, "")
                for a in [
                    "file_id",
                    "project",
                    "source_name",
                    "member",
                    "mode",
                    "scale",
                    "n",
                    "n_input",
                    "features",
                    "gene_id",
                    "metadata_v",
                ]
            },
            reason=ex.get(v["file_id"], ""),
        )
        for k, v in sorted(u.items())
    ],
)
for typ, sel in [
    ("available", u),
    ("selected", {k: v for k, v in u.items() if v["file_id"] not in ex}),
]:
    print(
        typ,
        len(sel),
        len(set(m["project"] for m in sel.values())),
        sum(m["n"] for m in sel.values()),
        sum(m["n"] for m in sel.values() if m["mode"] == "nucleus"),
    )
print("ibd", Counter(x.get("metadata_v") for x in u.values() if x["project"] == "GEO/GSE282122"))
