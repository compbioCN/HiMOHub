from shared import *

c = db(path("1") / "source_registry.sqlite")
d = {r["idx"]: r for r in rd("atlas/design.tsv")}
ids = defaultdict(dict)
p = {x["project"] for x in d.values()}
for x in c.execute(
    "select project,sample_id,donor_id,title,age_raw,sex,characteristics_json from geo_samples"
):
    if x["project"] in p:
        ids[x["project"]][x["sample_id"]] = x


def info(k, x):
    return ids[d[k]["project"]].get(x["sample"])


z = list(rd(tmp / "sample.tsv"))
for x in z:
    k = x["idx"]
    r = info(k, x)
    x["patient"] = ""
    if k in ("25", "26"):
        x["age"] = r["age_raw"]
        x["sex"] = r["sex"]
        assert x["age"] and x["sex"] in ("M", "F")
        d[k]["covariates"] = "age+sex"
    if k == "492":
        assert d[k]["project"] == "GEO/GSE6731"
        x["patient"] = re.sub(r"-Aff[0-9]*$", "", r["title"])
        d[k]["unit"] = "title_aggregated"
    if k == "299":
        assert r and d[k]["project"] == "GEO/GSE53306"
        x["patient"] = r["title"].split("-")[0]
    if k == "406":
        assert r and d[k]["project"] == "GEO/GSE177044"
        tags = dict(a.split(": ", 1) for a in json.loads(r["characteristics_json"]) if ": " in a)
        x["batch"] = tags["sequencing plate number (used for batch correction)"]
        x["age"] = tags.get("age", "")
for k, v in d.items():
    if v["design"] != "case_ref" or v["compartment"] == "unpooled":
        continue
    s = [x for x in z if x["idx"] == k]
    r = [info(k, x) for x in s if info(k, x)]
    a = Counter(x["donor_id"] for x in r if x["donor_id"])
    u = Counter()
    for i in r:
        for g in json.loads(i["characteristics_json"]):
            if re.match(
                r"^(?:patient|subject|donor|participant|individual)(?:[ _]?(id|code|#|number|no\.?))?: ",
                g.lower(),
            ):
                u[g] += 1
    if any(n > 1 for n in a.values()) or any(n > 1 for n in u.values()):
        print(k, v["project"], len(r), len(a), len(u), u.most_common(1))
d["299"].update(unit="subject_aggregated")
d["406"].update(covariates="batch")

# Restrict references to same enrollment phase. Keep source-normalization fixed.
m = []
for x in z:
    k = x["idx"]
    if k in ("447", "554"):
        tags = dict(
            a.split(": ", 1) for a in json.loads(info(k, x)["characteristics_json"]) if ": " in a
        )
        if k == "447" and tags["study"] != "Sepsis study":
            continue
        if k == "554":
            if tags["phase"] != "3" or tags["full cohort classification"] not in (
                "Asthma",
                "Control",
            ):
                continue
            assert (tags["full cohort classification"] == "Asthma") == (x["arm"] == "case")
            x["batch"] = tags["flow_cell_id"]
            d[k]["covariates"] = "batch"
    m.append(x)
for k in ("447", "554"):
    a = [x for x in m if x["idx"] == k]
    print(k, Counter((x["arm"], x["batch"]) for x in a))
    d[k]["n_input"] = len(a)
save(tmp / "model_units.tsv", m)
save("atlas/adjusted.tsv", d.values())
