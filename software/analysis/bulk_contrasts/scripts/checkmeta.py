from shared import *

c = db(path("1") / "source_registry.sqlite")
titles = {
    x["project"]: x["title"] for x in csv.DictReader(open(T / "project_qc.tsv"), delimiter="\t")
}
by = defaultdict(list)
for r in rd(tmp / "sample.tsv"):
    by[r["idx"]].append(r)
projects = {r["project"] for r in rd("atlas/design.tsv") if r["compartment"] != "unpooled"}
lookup = {
    (i["project"], i["sample_id"]): i
    for i in c.execute(
        "select project,sample_id,cell_type_raw,tissue_raw,source_name,characteristics_json,platform from geo_samples"
    )
    if i["project"] in projects
}
lookup = defaultdict(
    lambda: dict(cell_type_raw="missing", tissue_raw="", source_name="", characteristics_json=""),
    lookup,
)
a = []
for r in rd("atlas/design.tsv"):
    if r["compartment"] == "unpooled":
        continue
    k = r["idx"]
    p = r["project"]
    meta = [lookup[p, x["sample"]] for x in by[k]]
    ex = {x["arm"]: lookup[p, x["sample"]] for x in by[k]}

    def vals(t):
        return "|".join(i for i, _ in Counter(str(u[t] or "") for u in meta).most_common(4))[:110]

    def cleaning(v):
        return " ".join(str(v).replace(chr(34), "").split())

    a.append(
        dict(
            idx=k,
            project=p,
            comp=r["compartment"],
            cell=cleaning(vals("cell_type_raw")),
            tissue=cleaning(vals("tissue_raw")),
            source=cleaning(vals("source_name")),
            title=cleaning(titles.get(p, "")),
            case=cleaning(ex["case"]["characteristics_json"]),
            ref=cleaning(ex["control"]["characteristics_json"]),
        )
    )
save(tmp / "review.tsv", a)
