"""Inventory only, no participant crosswalk across projects. Seeded by registry."""

from q import *
import re, hashlib, statistics

Counter = collections.Counter


def group(rows, key):
    g = collections.defaultdict(list)
    for row in rows:
        g[row[key]].append(row)
    return g


def uniq(rows, key):
    return len({a[key] for a in rows if a[key]})


def have(rows, key):
    return sum(bool(a[key]) for a in rows)


def indexed(tab, key="file_id"):
    return {r[key]: r for r in tab}


def save_stats(rows, k):
    return dict(sorted(Counter(r[k] for r in rows).items()))


def is_usable(row):
    return row["disposition"] == "screened" and row["category"] == "result"


P = group(
    query(
        "select * from scope join diseases using(disease_id) order by project,disease_id,modality"
    ),
    "project",
)
ST = indexed(query("select * from pp join studies using(project)"), "project")
L = query("select * from pf order by project,file_id")
assert set(P) == {x["project"] for x in L}
pfiles = group(L, "project")
fp = group(L, "file_id")
QC = indexed(query("select * from pp join project_qc using(project)"), "project")
F = indexed(
    query(
        """select v.*, p.detected from ff join v_assets v using(file_id) join probes p using(file_id) order by file_id"""
    )
)
H = indexed(query("select * from ff join h5_inventory using(file_id)"))
M = indexed(query("select * from ff join mtx_qc using(file_id)"))
OG = group(
    query("select * from observations join pp using(project) order by project,source_table,obs_id"),
    "project",
)
GSM = group(
    query("select * from geo_samples join pp using(project) order by project,sample_id"), "project"
)
HD = group(
    query("select * from hca_donors join pp using(project) order by project,donor_id"), "project"
)
GSC = group(query("select * from h5_observations join ff using(file_id)"), "file_id")
CITE = group(query("select * from h5_feature_panels join ff using(file_id)"), "file_id")
Gref = {p: {r["sample_id"]: r for r in z} for p, z in GSM.items()}
links = []
formats_by_project = collections.defaultdict(Counter)
barcode_parts = set(z[k] for z in M.values() for k in ("barcode_file", "feature_file") if z[k])
for fid, f in F.items():
    name = f["name"]
    h = H.get(fid, {})
    mt = M.get(fid, {})
    if f["category"] == "annotation":
        typ = "annotation"
    elif h:
        typ = h["format"]
    elif mt:
        typ = "mtx"
    elif fid in barcode_parts or re.search(
        r"(features|genes|barcodes)(\.tsv|\.txt)(\.gz)?$", name, re.I
    ):
        typ = "feature_or_barcode"
    elif re.search(r"(?:^|[+])(?:tar|zip)$", s(f["detected"]), re.I):
        typ = "archive"
    elif re.search(r"\.rds|\.rdata|\.rda", name, re.I):
        typ = "serialized_R"
    elif re.search(r"\.csv|\.txt|\.tsv", name, re.I):
        typ = "text_or_table"
    else:
        typ = "other"
    f["format"] = typ
    gsms = set(re.findall(r"(?i)(?<![A-Z0-9])GSM[0-9]+(?![A-Z0-9])", name.upper()))
    f["gsm_candidates"] = gsms
    f["primary_rows"] = h.get("n_primary") if h.get("primary_column") else None
    f["scr_count"] = int(is_usable(f))
    f["obs_n"] = int(h.get("n_obs") or 0)
    f["h_donor_columns"] = h.get("donor_column")
    f["shared_file"] = int(len(fp[fid]) > 1)
    f["has_explicit_adt"] = int(any(not i["note"] for i in CITE[fid]))
    links.append(
        dict(
            file_id=fid,
            projects=cat(x["project"] for x in fp[fid]),
            n_projects=len(fp[fid]),
            name=name,
            category=f["category"],
            format=typ,
            detected=f["detected"],
            expected_bytes=f["expected_bytes"],
            actual_bytes=f["actual_bytes"],
            source_registry_state=f["source_state"],
            disposition=f["disposition"],
            flags=f["flags"],
            h5_status=h.get("status"),
            species_hint=h.get("species_hint") or mt.get("reference_hint"),
            matrix_columns_or_rows=h.get("n_obs") or mt.get("matrix_cols"),
            n_vars=h.get("n_vars") or mt.get("matrix_rows"),
            primary_rows=f["primary_rows"],
            called_barcodes=h.get("n_called"),
            mtx_match=mt.get("check_result"),
            barcode_file=mt.get("barcode_file"),
            feature_file=mt.get("feature_file"),
            feature_types=h.get("feature_types") or mt.get("feature_type"),
            adt_feature_rows=len(CITE[fid]),
            h5_donor_field=h.get("donor_column"),
            h5_sample_field=h.get("sample_column"),
            h5_condition_field=h.get("disease_column"),
            h5_tissue_field=h.get("tissue_column"),
            h5_label_field=h.get("cell_type_column"),
            h5_donor_codes=h.get("donor_count"),
            h5_sample_codes=h.get("sample_count"),
            h5_disease_labels=h.get("disease_count"),
            h5_cell_labels=h.get("cell_type_count"),
            h5_raw=h.get("raw_present"),
            h5_layers=h.get("layers"),
            h5_primary_field=h.get("primary_column"),
        )
    )
write("files.tsv", links)
assert len(links) == len(F)
linked = []
geo_files = collections.defaultdict(list)
geo_leads = []
for z in L:
    fid = z["file_id"]
    f = F[fid]
    p = z["project"]
    if f["category"] != "result":
        continue
    ids = f["gsm_candidates"]
    if len(ids) == 1 and p in Gref and next(iter(ids)) in Gref[p]:
        gsm = next(iter(ids))
        r = Gref[p][gsm]
        if f["format"] in ("mtx", "10x_h5", "h5ad", "loom") and is_usable(f):
            geo_files[p].append((gsm, fid))
        linked.append(
            dict(
                project=p,
                file_id=fid,
                gsm=gsm,
                format=f["format"],
                disposition=f["disposition"],
                has_donor=int(bool(r["donor_id"])),
                tissue=r["tissue"],
                group_label=r["group_label"],
                disease_id=r["disease_id"],
            )
        )
write("gsm_file_links.tsv", linked)


def stats(p, unit, v):
    cases = [r for r in v if r["group_label"] == "case"]
    hc = [r for r in v if r["group_label"] == "healthy_label"]
    return dict(
        project=p,
        unit=unit,
        n_records=len(v),
        distinct_samples=uniq(v, "sample_id"),
        n_with_candidate_donor=have(v, "subject_key"),
        distinct_donor_keys=uniq(v, "subject_key"),
        n_case_rows=len(cases),
        n_healthy_label_rows=len(hc),
        n_case_keys=uniq(cases, "subject_key"),
        n_healthy_keys=uniq(hc, "subject_key"),
        n_with_age=have(v, "age_raw"),
        n_with_sex=have(v, "sex"),
        n_with_visit=have(v, "time_state"),
        n_with_treatment=have(v, "treatment"),
        n_with_response=have(v, "response"),
        n_with_tissue=have(v, "tissue"),
        n_with_group_label=have(v, "group_label"),
        n_with_disease_id=have(v, "disease_id"),
        n_shared_file_rows=sum(F.get(x["file_id"], {}).get("shared_file", 0) for x in v),
        n_missing_sample_id=sum(not x["sample_id"] for x in v),
        n_cells_as_recorded=sum(int(r["aggregated_cells"] or 0) for r in v)
        if unit == "cell_group"
        else None,
        units_note="includes_secondary_groups"
        if unit == "cell_group"
        else "sample_or_assay_metadata",
    )


ginfo = []
for p in P:
    for u, v in group(OG[p], "unit").items():
        ginfo.append(stats(p, u, v))
    for dx in sorted(
        {r["disease_id"] for r in GSM[p] if r["disease_id"] and r["group_label"] == "case"}
    ):
        cases = [r for r in GSM[p] if r["disease_id"] == dx and r["group_label"] == "case"]
        for organ in sorted({r["tissue"] for r in cases if r["tissue"]}):
            ca = [r for r in cases if r["tissue"] == organ]
            co = [r for r in GSM[p] if r["tissue"] == organ and r["group_label"] == "healthy_label"]
            if not co:
                continue
            files = {i for i, f in geo_files[p]}
            b = lambda l: {r["donor_id"] for r in l if r["donor_id"]}
            a = b(ca)
            c = b(co)
            geo_leads.append(
                dict(
                    project=p,
                    disease_id=dx,
                    tissue=organ,
                    case_gsm=len(ca),
                    control_gsm=len(co),
                    case_codes=len(a),
                    control_codes=len(c),
                    shared_codes=len(a & c),
                    rows_without_code=sum(not r["donor_id"] for r in ca + co),
                    case_gsm_with_matrix=sum(r["sample_id"] in files for r in ca),
                    control_gsm_with_matrix=sum(r["sample_id"] in files for r in co),
                    risk=QC[p]["review_flags"],
                )
            )
write("observation_coverage.tsv", ginfo)
write("geo_contrast_leads.tsv", geo_leads)


def label(s0):
    src = s(s0)
    a = bool(re.search(r"single[ -]?nuc(?:lei|leus|lear)|\bsn[- ]?rna|\bnuclei\b", src, re.I))
    b = bool(re.search(r"single[ -]?cell|\bsc[- ]?rna", src, re.I))
    return "both_terms" if a and b else "nucleus_term" if a else "cell_term" if b else "unspecified"


def status(row):
    if not row["n_screened_result"]:
        if row["n_deferred"] and row["n_deferred"] == row["n_result"]:
            return "pending_download"
        if row["n_secondary"] and row["n_secondary"] == row["n_result"]:
            return "secondary_only"
        if row["n_subset"]:
            return "subset_required"
        return "source_hold"
    if row["h5ad_with_donor_condition_and_cell_label"] > 0:
        return "review_h5ad_labels"
    if row["n_with_gsm_and_donor_matrix"] > 0:
        return "link_gsm_design"
    if row["n_10x"] or row["n_mtx_ok"] or row["n_loom"] or row["n_h5ad"]:
        return "recover_design_or_labels"
    if row["n_archive"] + row["n_r_objects"] > 0:
        return "inspect_archive_or_R"
    return "inspect_other_formats"


projects = []
for p, ref in P.items():
    st = ST[p]
    qc = QC[p]
    fls = [F[x["file_id"]] for x in pfiles[p]]
    ids = [a["file_id"] for a in fls]
    fmt = Counter(a["format"] for a in fls)
    state = Counter(a["disposition"] for a in fls)
    h5ad = [H[k] for k in ids if k in H and H[k]["format"] == "h5ad"]
    cellgr = [
        r
        for r in OG[p]
        if r["unit"] == "cell_group"
        and not set(s(r["flags"]).split("|")) & {"non_primary", "nonprimary"}
        and F.get(r["file_id"], {}).get("disposition") in ("screened", "subset_review")
    ]
    samples = [r for r in OG[p] if r["unit"] != "cell_group"]
    gm = {gsm for gsm, f in geo_files[p]}
    a = dict(
        project=p,
        source=st["source"],
        accession=st["accession"],
        disease_ids=cat(r["disease_id"] for r in ref),
        diseases=cat(r["disease"] for r in ref),
        modalities=cat(r["modality"] for r in ref),
        n_rna=int(any(r["modality"].startswith("单细胞/") for r in ref)),
        n_cite=int(any(r["modality"].startswith("单细胞表面") for r in ref)),
        term_from_title=label(st["title"]),
        n_files=len(fls),
        n_result=len(fls) - fmt["annotation"],
        n_annotation=fmt["annotation"],
        n_screened_result=state["screened"],
        n_deferred=state["defer"],
        n_secondary=state["reuse_only"],
        n_subset=state["subset_review"],
        n_species_hold=state["exclude_mouse"] + state["review_species"],
        n_shared_files=sum(f["shared_file"] for f in fls),
        n_h5ad=len(h5ad),
        n_h5ad_read_ok=sum(h["status"] == "ok" for h in h5ad),
        n_h5ad_rows=sum(int(h["n_obs"] or 0) for h in h5ad),
        h5ad_with_donor_condition_and_cell_label=sum(
            bool(h["donor_column"] and h["disease_column"] and h["cell_type_column"])
            and F[h["file_id"]]["disposition"] == "screened"
            for h in h5ad
        ),
        n_10x=fmt["10x_h5"],
        n_loom=fmt["loom"],
        n_mtx=fmt["mtx"],
        n_mtx_ok=sum(
            k in M and M[k]["check_result"] == "dimensions_match" and is_usable(F[k]) for k in ids
        ),
        n_adt_h5=sum(f["has_explicit_adt"] for f in fls),
        n_archive=fmt["archive"],
        n_r_objects=fmt["serialized_R"],
        n_gsm=len(GSM[p]),
        n_gsm_with_matrix=len(gm),
        n_with_gsm_and_donor_matrix=sum(bool(Gref[p][i]["donor_id"]) for i in gm),
        n_hca_donor_codes=uniq(HD[p], "donor_id"),
        n_sample_metadata_rows=len(samples),
        n_sample_codes=uniq(samples, "sample_id"),
        n_sample_donor_keys=uniq(samples, "subject_key"),
        n_group_rows=len(cellgr),
        n_group_sample_codes=uniq(cellgr, "sample_id"),
        n_group_donor_keys=uniq(cellgr, "subject_key"),
        n_group_annotation_rows=sum(int(r["aggregated_cells"] or 0) for r in cellgr),
        block_id=qc["block_id"],
        block_projects=qc["block_projects"],
        source_registry_flags=qc["review_flags"],
        title=st["title"],
        study_url=st["study_url"],
    )
    a["review_step"] = status(a)
    projects.append(a)
write("projects.tsv", projects)
write("cite_projects.tsv", [p for p in projects if p["n_cite"]])
pr = indexed(projects, "project")
disease = []
for dx, records in sorted(group([r for v in P.values() for r in v], "disease_id").items()):
    ps = {v["project"] for v in records}
    fids = {x["file_id"] for p in ps for x in pfiles[p]}
    disease.append(
        dict(
            disease_id=dx,
            system=records[0]["system"],
            disease=records[0]["disease"],
            projects=len(ps),
            rna_projects=sum(p["modality"].startswith("单细胞/") for p in records),
            cite_projects=sum(p["modality"].startswith("单细胞表面") for p in records),
            screened_projects=sum(pr[p]["n_screened_result"] > 0 for p in ps),
            review_blocks=len({pr[p]["block_id"] for p in ps}),
            n_files_in_projects=len(fids),
            n_sample_donor_projects=sum(pr[p]["n_sample_donor_keys"] > 0 for p in ps),
            n_h5_donor_projects=sum(pr[p]["n_group_donor_keys"] > 0 for p in ps),
            h5ad_label_projects=sum(pr[p]["review_step"] == "review_h5ad_labels" for p in ps),
            n_gsm_donor_matrix_projects=sum(pr[p]["n_with_gsm_and_donor_matrix"] > 0 for p in ps),
        )
    )
write("disease_coverage.tsv", disease)
blocks = group(projects, "block_id")
write(
    "overlap_review.tsv",
    [
        dict(
            block_id=b,
            n_sc_projects=len(v),
            n_all_projects=v[0]["block_projects"],
            projects=cat(r["project"] for r in v),
            disease_ids=cat(dx for r in v for dx in r["disease_ids"].split("|")),
        )
        for b, v in sorted(blocks.items())
        if int(v[0]["block_projects"]) > 1
    ],
)
summary = dict(
    projects=len(P),
    sc_projects=sum(i["n_rna"] for i in projects),
    cite_projects=sum(i["n_cite"] for i in projects),
    combined=sum(i["n_cite"] * i["n_rna"] for i in projects),
    diseases=len(disease),
    systems=len(set(i["system"] for i in disease)),
    sources=save_stats(projects, "source"),
    title_terms=save_stats(projects, "term_from_title"),
    next=save_stats(projects, "review_step"),
    project_file_links=len(L),
    files=len(F),
    shared_files=sum(f["shared_file"] for f in F.values()),
    file_types=save_stats(links, "format"),
    dispositions=save_stats(links, "disposition"),
    mtx_check=save_stats(M.values(), "check_result"),
    h5ad_observation_rows=sum(int(z["n_obs"] or 0) for z in H.values() if z["format"] == "h5ad"),
    groups=len(blocks),
    blocks_with_multiple_sc=sum(len(v) > 1 for v in blocks.values()),
    n_sample_donor_projects=sum(i["n_sample_donor_keys"] > 0 for i in projects),
    n_h5_donor_projects=sum(i["n_group_donor_keys"] > 0 for i in projects),
    n_with_donor_any_evidence=sum(
        (i["n_group_donor_keys"] + i["n_sample_donor_keys"] + i["n_hca_donor_codes"]) > 0
        for i in projects
    ),
    gsm_mtx_or_h5_links=sum(i["n_gsm_with_matrix"] for i in projects),
    gsm_with_matrix_and_code=sum(i["n_with_gsm_and_donor_matrix"] for i in projects),
    blocks_with_external_or_internal_overlap=sum(
        int(v[0]["block_projects"]) > 1 for v in blocks.values()
    ),
    geo_comparison_leads=len(geo_leads),
    metadata_by_unit={
        u: {
            key: sum(i[key] for i in rows)
            for key in (
                "n_records",
                "distinct_samples",
                "n_with_candidate_donor",
                "distinct_donor_keys",
                "n_case_rows",
                "n_healthy_label_rows",
            )
        }
        for u, rows in group(ginfo, "unit").items()
    },
)
assert (
    summary["projects"] == summary["sc_projects"] + summary["cite_projects"] - summary["combined"]
)
assert sum(summary["file_types"].values()) == summary["files"]
assert len(P) == len(pr) == len(set(z["project"] for z in L))
(base / "summary.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n")
print(json.dumps(summary, indent=2, ensure_ascii=False))
