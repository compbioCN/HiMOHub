from jobs import *

jobs = group(read("jobs.tsv"), "project")
pfiles = group(links, "project")
flinks = group(links, "file_id")
geo = []
gsms = defaultdict(dict)
for x in read(P / "geo_samples.tsv.gz"):
    k = x["project"]
    if k not in projects:
        continue
    c = x["sample_id"]
    if c in gsms[k]:
        continue
    z = {
        q: x[q]
        for q in [
            "project",
            "sample_id",
            "platform",
            "organism",
            "tissue_raw",
            "tissue",
            "disease_raw",
            "group_label",
            "time_state",
            "treatment",
            "response",
            "sex",
            "cell_type_raw",
            "donor_field",
            "qc_flags",
        ]
    }
    z["donor_code"] = tag(k + "|" + x["donor_id"]) if x["donor_id"] else ""
    geo.append(z)
    gsms[k][c] = z
save("geo_samples.tsv.gz", geo)
otherobs = []
for x in read(P / "observations.tsv.gz"):
    k = x["project"]
    if k not in projects or k.startswith("GEO/"):
        continue
    otherobs.append(
        {
            **{
                q: x[q]
                for q in [
                    "project",
                    "file_id",
                    "source_table",
                    "unit",
                    "organism",
                    "disease_id",
                    "group_label",
                    "tissue",
                    "time_state",
                    "treatment",
                    "response",
                    "aggregated_cells",
                    "flags",
                ]
            },
            **{q: tag(k + "|" + x[q]) if x[q] else "" for q in ["sample_id", "subject_key"]},
        }
    )
save("other_samples.tsv.gz", otherobs)
obsrows = group(otherobs, "project")
review = key(B / "geo/matrix_review.tsv")
seq = {
    f: z
    for t in ("h5", "mtx")
    if Path(t + "_libraries.tsv").exists()
    for f, z in key(t + "_libraries.tsv").items()
}
preview = key("table_preview.tsv")
o = key("obs_index.tsv") if Path("obs_index.tsv").exists() else {}
rinfo = key(F / "inventory/h5ad.tsv")
fixed = key(M / "repair/checks.tsv")
rows = []
for i in sorted(ids):
    a = manifest[i]
    p = probes[i]
    idx = index[i]
    h = h5.get(i, {})
    q = mtx.get(i, {})
    f = review.get(i, {})
    s = seq.get(i, {})
    r = o.get(i, {})
    k = flinks[i][0]["project"]
    g = re.search(r"GSM[0-9]+", a["name"])
    gsm = g[0] if g and g[0] in gsms[k] else ""
    typ = h.get("format") or ("mtx" if q else f.get("kind") or p["detected"])
    ref = h.get("species_hint") or q.get("reference_hint", "")
    stat = (
        "annotation"
        if a["category"] != "result"
        else "mouse"
        if ref == "mouse" or idx["disposition"] == "exclude_mouse"
        else "repaired_archive"
        if i in fixed
        else "h5ad_obs"
        if r.get("status") == "ok"
        else "qc_library"
        if s.get("status") == "ok"
        else "hdf5_structure"
        if h.get("status") == "ok"
        else "mtx_adt"
        if q.get("feature_type") == "Antibody Capture"
        else "mtx_structure"
        if q.get("check_result") == "dimensions_match"
        else "review"
    )
    rows.append(
        dict(
            file_id=i,
            project=union(x["project"] for x in flinks[i]),
            name=a["name"],
            category=a["category"],
            format=typ,
            stage=stat,
            reference_hint=ref,
            bytes=a["expected_bytes"],
            gsm=gsm,
            mtx_check=q.get("check_result", ""),
            features=q.get("feature_type", "") or h.get("feature_types", ""),
            barcode_file=q.get("barcode_file", ""),
            gene_file=q.get("feature_file", ""),
            n_obs=r.get("n") or h.get("n_obs", "") or q.get("matrix_cols", ""),
            n_primary=r.get("nprimary", "") if r else h.get("n_primary", ""),
            n_vars=h.get("n_vars", "") or q.get("matrix_rows", ""),
            preview=preview.get(i, {}).get("classification", ""),
            prior_state=idx["disposition"],
            prior_flags=idx["flags"],
            prior_h5ad_note=rinfo.get(i, {}).get("stage3_disposition", ""),
            scan=s.get("status", "") or r.get("status", ""),
            note=s.get("note", "") or r.get("error", "") or f.get("group_role", ""),
            qc_barcodes=s.get("pass_barcodes", ""),
            url=a["url"],
        )
    )
save("files.tsv.gz", rows)
fmap = {z["file_id"]: z for z in rows}
main6 = {r["project"] for r in read(R / "reference/sc_models.tsv")}
u = []
X = []
for k, r in projects.items():
    z = st[k]
    g = registry.get(k, {})
    jobs0 = jobs[k]
    j = [x for x in jobs0 if x["role"] == "modeled"]
    d = [x for x in jobs0 if x not in j]
    ids0 = sorted(set(x["file_id"] for x in pfiles[k]))
    results = [fmap[i] for i in ids0 if manifest[i]["category"] == "result"]
    fq = Counter(x["stage"] for x in results)
    h = [o[i] for i in ids0 if i in o and o[i]["status"] == "ok"]
    s = [
        seq[i]
        for i in ids0
        if i in seq and seq[i]["status"] == "ok" and ti(seq[i]["pass_barcodes"]) > 0
    ]
    support = "RNA" if sc in r["modality"] else "CITE_adjacent"
    level = (
        "model"
        if j
        else "description"
        if d
        else "library_qc"
        if s
        else "obs_only"
        if h
        else "matrix_structure"
        if fq["hdf5_structure"] + fq["mtx_structure"]
        else "source_only"
    )
    for did in r["registered_ids"].split("|"):
        X.append(dict(project=k, disease_id=did, relation="registered", job=""))
    for x in jobs0:
        X.append(dict(project=k, disease_id=x["disease_id"], relation=x["role"], job=x["job"]))
    u.append(
        dict(
            project=k,
            source=z["source"],
            scope=support,
            registered=r["registered_ids"],
            modeled=union(x["disease_id"] for x in j),
            descriptive=union(x["disease_id"] for x in d),
            block=blocks[k],
            level=level,
            program_transfer_primary=int(k in main6),
            n_files=len(ids0),
            n_results=len(results),
            n_numeric_previews=sum(x["preview"] == "wide_numeric_preview" for x in results),
            n_structural=sum(
                fq[b] for b in ["mtx_structure", "hdf5_structure", "qc_library", "h5ad_obs"]
            ),
            n_mtx=sum(x["format"] == "mtx" for x in results),
            n_h5ad=len(h),
            h5ad_with_labels=sum(ti(x["nlabels"]) > 0 for x in h),
            h5ad_with_donor=sum(ti(x["ndonor_codes"]) > 0 for x in h),
            h5ad_with_primary=sum(ti(x["nprimary"]) > 0 for x in h),
            n_libraries=len(s),
            n_gsm=len(gsms[k]),
            n_gsm_donor_codes=len({v["donor_code"] for v in gsms[k].values()} - {""}),
            n_other_meta=len(obsrows[k]),
            n_models=len(j),
            n_desc=len(d),
            model_obs=sum(ti(x["allocated"]) for x in j),
            supplemental_obs=sum(ti(x["allocated"]) for x in d),
            jobs=union(x["job"] for x in jobs0),
            species=z["species"],
            prior_status=g.get("status", r["status"]),
            reason=g.get("reason", "") or r["reason"] or r["details"],
            title=z["title"],
            doi=z["doi"],
            url=r["url"],
        )
    )
save("projects.tsv", u)
save("projects_dx.tsv", X)
q = key(P / "diseases.tsv", "disease_id")
q["CLE"] = dict(disease_id="CLE", system="补充标签", disease="皮肤红斑狼疮（未映射到系统性狼疮）")
byid = {z["project"]: z for z in u}


def describe(r):
    v = [z for z in r if z["scope"] == "RNA"]
    return dict(
        registered=len(v),
        adjacent=len(r) - len(v),
        with_files=sum(z["n_results"] > 0 for z in v),
        structural=sum(z["n_structural"] > 0 for z in v),
        any_qc=sum(z["level"] in ("model", "description", "library_qc") for z in v),
        with_h5ad=sum(z["n_h5ad"] > 0 for z in v),
        with_gsm=sum(z["n_gsm"] > 0 for z in v),
        n_blocks=len(set(z["block"] for z in v)),
    )


dx = []
for did, z in q.items():
    v = [x for x in X if x["disease_id"] == did]
    reg = [byid[x["project"]] for x in v if x["relation"] == "registered"]
    actual = set(x["project"] for x in v if x["relation"] != "registered")
    mod = set(x["project"] for x in v if x["relation"] == "modeled")
    dx.append(
        dict(
            **z,
            **describe(reg),
            modeled_actual=len(mod),
            model_or_descriptive_actual=len(actual),
            projects_actual=union(actual),
        )
    )
save("diseases.tsv", dx)
save(
    "sources.tsv",
    [
        dict(
            source=k,
            **describe(v),
            modeled=sum(bool(z["n_models"]) for z in v),
            descriptive_only=sum(z["level"] == "description" for z in v),
            new_library_only=sum(z["level"] == "library_qc" for z in v),
        )
        for k, v in group(u, "source").items()
    ],
)
print("inventory", describe(u))
print("levels", Counter(z["level"] for z in u if z["scope"] == "RNA"))
print(
    "formal codes",
    sum(z["modeled_actual"] > 0 for z in dx[:-1]),
    sum(z["model_or_descriptive_actual"] > 0 for z in dx[:-1]),
    len(dx),
)
print("sample", len(geo), len(otherobs))
