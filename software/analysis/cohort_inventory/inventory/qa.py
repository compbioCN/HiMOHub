from jobs import *

jobs = list(read("jobs.tsv"))
p = list(read("projects.tsv"))
d = list(read("diseases.tsv"))
links_sc = [x for x in links if sc in x["modality"]]
assert len(p) == 384 and len({x["project"] for x in p}) == 384 and len(d) == 61
m = [x for x in p if x["scope"] == "RNA"]
assert len(m) == 379
pre = [x for x in jobs if x["role"] != "supplemental_description"]
a = [x for x in jobs if x["role"] == "supplemental_description"]
met = list(read("obs_index.tsv"))
profs = Counter()
for x in read("obs_profiles.tsv.gz"):
    profs[x["file_id"]] += int(x["n"])
for x in met:
    if x["status"] == "ok":
        assert int(x["n"]) == profs[x["file_id"]]
        h = h5[x["file_id"]]
        if h["n_obs"]:
            assert int(h["n_obs"]) == int(x["n"])
        if h["n_primary"] != "" and x["nprimary"] != "":
            assert int(h["n_primary"]) == int(x["nprimary"])
y = list(read("library_score_qc.tsv"))
z = list(read("library_scores.tsv.gz"))
assert len(z) == sum(ti(t["n_programs"]) for t in y)
assert all(0 <= float(x["mean_percentile"]) <= 100 for x in z)
q = dict(
    registered=len(m),
    registered_blocks=len({x["block"] for x in m}),
    diseases_with_registration=sum(ti(x["registered"]) > 0 for x in d),
    registered_files=len({x["file_id"] for x in links_sc}),
    files_incl_adjacent=len(ids),
    adjacent_CITE=5,
    levels=Counter(r["level"] for r in m),
    source=Counter(r["source"] for r in m),
    primary_jobs=len(pre),
    all_jobs=len(jobs),
    all_model_projects=len({r["project"] for r in jobs if r["role"] == "modeled"}),
    all_jobs_projects=len({r["project"] for r in jobs}),
    modeled_diseases=sum(ti(x["modeled_actual"]) > 0 for x in d[:-1]),
    all_jobs_diseases_in_scope=sum(ti(x["model_or_descriptive_actual"]) > 0 for x in d[:-1]),
    other_CLE=ti(d[-1]["model_or_descriptive_actual"]),
    primary_cells=sum(ti(t["allocated"]) for t in pre if t["suspension"] == "cell"),
    primary_nuclei=sum(ti(t["allocated"]) for t in pre if t["suspension"] == "nucleus"),
    description_extra=sum(ti(t["allocated"]) for t in a),
    annotated_files=sum(ti(x["nlabels"]) > 0 for x in met),
    h5ad_observation_status=Counter(x["status"] for x in met),
    geo_rows=sum(1 for x in read("geo_samples.tsv.gz")),
    other_rows=sum(1 for x in read("other_samples.tsv.gz")),
    table_preview=Counter(x["classification"] for x in read("table_preview.tsv")),
    library_counts={
        k: Counter(x["status"] for x in read(k + "_libraries.tsv")) for k in ["h5", "mtx"]
    },
    libraries_qc_usable=sum(ti(x["pass_barcodes"]) > 0 for x in y),
    pass_barcodes=sum(ti(x["pass_barcodes"]) for x in y),
    profiles=len(z),
    profile_files=len({x["file_id"] for x in z}),
    profile_projects=len({x["project"] for x in z}),
    profile_projects_sc=len({x["project"] for x in z} & {t["project"] for t in m}),
)
assert q["primary_cells"] == 5595017 and q["primary_nuclei"] == 2677381 + 21396
assert q["registered_files"] == 13567 and q["diseases_with_registration"] == 50
Path("QA.json").write_text(json.dumps(q, ensure_ascii=False, indent=2) + "\n")
print(q)
