"""Build auditable project and contrast queues. Exact identifiers only. No clinical inference."""

from scan import *
import hashlib, unicodedata

os.umask(0o077)
D = connect()
files = candidates(D)


def rows(sql):
    return [dict(r) for r in D.execute(sql)]


def save(name, data):
    assert data, name
    h = list(data[0])
    with (gzip.open if name.endswith(".gz") else open)(
        R / name, "wt", encoding="utf-8", newline=""
    ) as out:
        w = csv.DictWriter(out, fieldnames=h, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(data)


def uniq(x):
    return "|".join(sorted(set(str(v) for v in x if v)))


def trim(x):
    return x.strip() if x else ""


meta = rows(
    "select s.project, s.modality, q.*, t.source, t.species, t.dedup_priority from scope s join project_qc q using(project) join studies t using(project) order by 1"
)
projects = {r["project"]: r for r in meta}
keys = defaultdict(list)
pByKey = defaultdict(set)
for r in rows("select project,file_id from pfiles order by project,file_id"):
    keys[r["project"]].append(r["file_id"])
    pByKey[r["file_id"]].add(r["project"])
with gzip.open(CACHE, "rt") as f:
    cache = {x["file_id"]: x for x in map(json.loads, f)}
assert cache.keys() == files.keys()
assert all(cache[k]["fp"] == files[k]["first_sha256"] for k in files)
geo = defaultdict(dict)
alias = defaultdict(lambda: defaultdict(dict))
ext = defaultdict(set)
single_by_file = defaultdict(set)
for o in rows("""SELECT g.project,g.sample_id,g.platform,g.title,g.biosample,g.sra_experiment,g.tissue,g.organism,g.cell_type_raw,g.qc_flags,g.characteristics_json,
 g.sex,g.age_raw,g.time_raw,g.treatment_raw,g.donor_id, o.subject_key,o.group_label,o.disease_id,o.review_state,o.flags
 FROM geo_samples g JOIN scope USING(project) JOIN observations o ON (o.project=g.project and o.unit='gsm' and o.sample_id=g.sample_id)"""):
    p, sid = o["project"], o["sample_id"]
    geo[p][sid] = o
    for field, how in [
        ("sample_id", "GSM"),
        ("title", "GEO_title"),
        ("biosample", "BioSample"),
        ("sra_experiment", "SRA_experiment"),
    ]:
        ident = trim(o[field])
        if ident:
            alias[p][ident].setdefault(sid, how)
for x in rows("select a.* from public_observations a join scope using(project)"):
    p = x["project"]
    sid = (x["assay_id"] if p.startswith("ENA/") else x["sample_id"]) or x["assay_id"]
    if not sid:
        continue
    ext[p].add(sid)
    for k in ("sample_id", "assay_id"):
        if x[k]:
            alias[p][x[k]].setdefault(sid, k)
    if x["unit"] == "sdrf_assay" and x["detail"]:
        for s in json.loads(x["detail"]).get("files", []):
            single_by_file[p, s].add(sid)
manual = {}
for r in rows("select file_id,sample_id,data_col_1based,matrix_column from paired_visits"):
    manual[r["file_id"], r["data_col_1based"]] = (
        r["sample_id"],
        r["matrix_column"],
        "paired_index",
    )
for r in rows(
    'select rna_file,rna_col_1based,rna_gsm,specimen_code from oral_assay_links where status="metadata_match"'
):
    manual[r["rna_file"], r["rna_col_1based"]] = (r["rna_gsm"], r["specimen_code"], "oral_index")


def isstat(h):
    return bool(
        re.search(
            r"(^|[^a-z])(padj|p[._ -]?val(ue)?|q[._ -]?val(ue)?|p_adj|fdr|t.stat(istic)?|log2?[_ .-]?fc|base[._ ]?mean|fold[._ -]?change|significant|adj.p.val|log[ _-]?fold[ _-]?change)([^a-z]|$)",
            h,
            re.I,
        )
    )


def flags_class(f, v):
    name = f["name"]
    l = name.lower()
    fmt = f["detected"]
    r = f["role"]
    g = v["header"]
    z = set()
    sig = ""
    nc = len(v.get("numeric", []))
    w = v.get("width", 0)
    lead = " ".join(v.get("first", []))
    free = " ".join(g[:40])
    maybe = "unknown"
    if v["check"] == "metadata":
        return "annotation", "", ""
    if v["check"] == "held":
        return "held", "", "source_registry_hold"
    if v.get("mouse"):
        z.add("mouse_feature_ids")
    if re.search("AFFX-SNP_|^SNP_A-|^rs[0-9]{4,}", lead, re.I):
        z.add("variant_features")
    if v.get("check") == "error":
        z.add("scan_error")
    if v.get("suffix_mismatch"):
        z.add("variable_width")
    if v.get("line", 1) > 1 and r != "series_matrix":
        z.add("preamble")
    if v.get("offset"):
        z.add("missing_header_cell")
    if fmt == "xlsx":
        z.add("first_sheet")
    if re.search(
        r"(^|[_ .-])(miRNA|miR|circRNA|circ|lncRNA|non.?coding|smallRNA|snoRNA|sncRNA)([_ .-]|$)",
        name,
        re.I,
    ):
        z.add("noncoding_name")
    if re.search(
        r"(^|[_ .-])(exon|isoform|transcript|psi|splicing|junctions?)([_ .-]|$)", name, re.I
    ) or re.search(r"^ENST|^NM_[0-9]+\.", lead):
        z.add("check_feature_level")
    if re.search(r"(^|[_ .-])(RCC|nanostring)([_ .-]|$)", name, re.I):
        z.add("targeted_panel")
    if "mouse_feature_ids" in z:
        return "species_review", "", uniq(z)
    if "variant_features" in z:
        return "variant_array", "", uniq(z)
    if r == "signal_track":
        return "coverage_track", "", uniq(z)
    if fmt.endswith("CHP"):
        return "CHP", "array_binary", uniq(z)
    if r == "analysis_object" or fmt.endswith("R_or_xz"):
        return "serialized_object", "", uniq(z)
    if fmt == "HDF5":
        return "binary_assay", "", uniq(z)
    if fmt.endswith("xls") or fmt == "zip":
        return "workbook_or_archive", "", uniq(z)
    if v["check"] == "binary":
        return "binary_review", "", uniq(z)
    if "targeted_panel" in z:
        return "targeted_panel", "", uniq(z)
    if "transposed" in l:
        return "orientation_review", "", uniq(z)
    if v["check"] != "preview":
        return "manual_structure", "", uniq(z)
    if r == "series_matrix":
        maybe = "deposited_signal"
    elif r == "bulk 基因计数":
        maybe = "NCBI_counts"
    elif f["source"] == "ENA" and "gene_sums" in l:
        maybe = "recount_gene_sums"
    elif f["modality"] == "表达芯片":
        maybe = "array_supplement"
    elif re.search(r"\b(tpm|fpkm|rpkm|cpm)\b", free, re.I) or re.search(r"(tpm|fpkm|rpkm|cpm)", l):
        maybe = "abundance_or_mixed"
    elif re.search("norm|vst|rlog|adjusted|log2", l):
        maybe = "transformed_name"
    elif "count" in l:
        maybe = "count_name"
    if maybe in ("count_name", "NCBI_counts") and v.get("fraction"):
        z.add("fraction_in_numeric_preview")
    if maybe in ("count_name", "NCBI_counts") and v.get("neg"):
        z.add("negative_in_numeric_preview")
    if r == "series_matrix":
        nc = sum(i > 1 for i in v.get("numeric", []))
        if nc < 0.7 * (w - 1):
            z.add("sparse_preview")
        return ("series_signal" if nc else "series_check_values"), maybe, uniq(z)
    if re.match(r"^GSM\d+", name):
        return ("sample_table" if nc else "sample_review"), maybe, uniq(z)
    if isstat(free) or re.search(
        "differential|fold[-_ ]?change|_deg[._]|_volcano|significant|analysis_results", l
    ):
        return "summary_or_mixed", maybe, uniq(z)
    if w >= 3 and nc >= 2 and nc >= max(2, (w - 1) * 0.43):
        return "wide_candidate", maybe, uniq(z)
    if w >= 3 and nc >= 3:
        return "wide_review", maybe, uniq(z)
    if nc >= 1:
        return "narrow_or_per_sample", maybe, uniq(z)
    return "manual_structure", maybe, uniq(z)


matrix_types = {"wide_candidate", "wide_review", "series_signal"}
extra_types = {"summary_or_mixed", "series_check_values"}


def matching(p, k, d):
    v = cache[k]
    header = v["header"]
    candidates = defaultdict(list)
    name = files[k]["name"]
    if d["class"] not in matrix_types | extra_types:
        return {}
    for i, h in enumerate(header, 1):
        if not h or len(h) >= 192:
            continue
        if (k, i) in manual:
            sid, hn, why = manual[k, i]
            assert hn == h, (name, i, hn, h)
        elif h in alias[p] and len(alias[p][h]) == 1:
            sid, why = next(iter(alias[p][h].items()))
            if why != "GSM" and i not in v.get("numeric", []):
                continue
        else:
            continue
        if i == 1 and not re.fullmatch("GSM[0-9]+", h):
            continue
        candidates[sid].append((i, h, why))
    return {s: q[0] for s, q in candidates.items() if len(q) == 1}


ff = []
col = []
pf = []
links = defaultdict(dict)
per_file = defaultdict(dict)
gather = defaultdict(dict)
for k, f in sorted(files.items()):
    v = cache[k]
    kind, scale, flags = flags_class(f, v)
    r = dict(
        file_id=k,
        modality=f["modality"],
        projects=uniq(pByKey[k]),
        name=f["name"],
        source=f["source"],
        category=f["category"],
        role=f["role"],
        **{"class": kind},
        scale_hint=scale,
        flags=flags,
        format=f["detected"],
        header_check=v["check"],
        separator=v["sep"],
        header_row=v.get("line"),
        leading_header_gap=v.get("offset"),
        n_fields=v.get("width"),
        n_numeric_fields=len(v["numeric"]) if "numeric" in v else "",
        preview_rows=v.get("rows"),
        n_objects_links=len(pByKey[k]),
        n_sample_links_max=0,
        bytes=f["expected_bytes"],
    )
    for p in sorted(pByKey[k]):
        lm = matching(p, k, r)
        num = set(v.get("numeric", []))
        refs = geo[p] or ext[p]
        fname = f["name"]
        sid = ""
        for s, (i, h, how) in sorted(lm.items(), key=lambda x: x[1][0]):
            assert s in refs, (p, s)
            col.append(
                dict(
                    project=p,
                    file_id=k,
                    sample_id=s,
                    data_col_1based=i,
                    matrix_column=h,
                    match_type=how,
                    numeric_preview=int(i in num),
                    assay_candidate=int(kind in matrix_types),
                )
            )
        # A sample-associated filename is a locator, not an assigned matrix column.
        g = re.match(r"^(GSM\d+)(?:_|\.|-)", fname)
        if g and g[1] in geo[p]:
            sid = g[1]
        elif len(single_by_file[p, fname]) == 1:
            sid = next(iter(single_by_file[p, fname]))
        if sid and kind in {"sample_table", "narrow_or_per_sample"}:
            per_file[p][k] = sid
        if kind in matrix_types:
            links[p][k] = set(lm)
        nsum = len(lm)
        num_matched = sum(1 for i, h, how in lm.values() if i in num)
        pf.append(
            dict(
                project=p,
                file_id=k,
                file_class=kind,
                reference_records=len(refs),
                linked_columns=nsum,
                numeric_links=num_matched,
                filename_sample=sid,
                methods=uniq(v[2] for v in lm.values()),
                status=(
                    "sample_column_candidate"
                    if lm and kind in matrix_types
                    else "nonprimary_column"
                    if lm
                    else "sample_locator"
                    if sid
                    else "unlinked"
                ),
            )
        )
        gather[p][k] = r
        r["n_sample_links_max"] = max(nsum, r["n_sample_links_max"])
    ff.append(r)
save("files.tsv", ff)
save("file_projects.tsv", pf)
save("column_links.tsv.gz", col)
print("file class", Counter(o["class"] for o in ff))
print("columns", len(col), Counter(x["match_type"] for x in col))


def choose(p, syms):
    priority = {
        "NCBI_counts": 0,
        "deposited_signal": 1,
        "count_name": 2,
        "recount_gene_sums": 3,
        "unknown": 4,
    }
    if not links[p]:
        return ""
    return min(
        links[p],
        key=lambda k: (-len(syms & links[p][k]), priority.get(gather[p][k]["scale_hint"], 6), k),
    )


def risk_annot(r):
    flags = set()
    if r["block_projects"] > 1:
        flags.add("overlap_block")
    if r["project"] in ("GEO/GSE206285", "GEO/GSE207022"):
        flags.add("verify_shared_controls")
    if r["review_stage"] == "scope_review":
        flags.add("verify_population")
    if r["review_stage"] == "paired_pilot":
        flags.add("longitudinal_pilot")
    if not r["observation_rows"]:
        flags.add("metadata_missing")
    n = r["title"].lower()
    if re.search(
        r"(?<!\w)(?:mirnas?|[ls]ncrnas?|circrna|non[- ]?coding|micrornas?|small rnas?|small non-coding|long noncoding|splicing|alternative polyadenylation)\b",
        n,
    ):
        flags.add("check_RNA_class")
    if re.search(
        r"\b(ex vivo|in vitro|cell lines?|induced pluripotent|organoids?|cultured|stimulation|stimulated|fibroblast.like synoviocytes|shrna|transfection|xenograft|ipscs?|knockout|knockdown|overexpression)\b",
        n,
    ):
        flags.add("model_or_perturbation_title")
    if re.search(r"\b(mouse|mice|murine|rat|rattus)\b", n):
        flags.add("animal_title")
    if re.search(
        r"\b(cancer|carcinoma|tumor|tumour|oncology|leukemia|melanoma|lymphoma|neoplasm)\b", n
    ):
        flags.add("oncology_title")
    if re.search(r"\b(microbiom\w*|microbial|metagenom\w*|metatranscript\w*)\b", n):
        flags.add("microbial_title")
    if re.search(r"\b(single[- ]cell|single[- ]nucleus|scRNA|snRNA)\b", n, re.I):
        flags.add("single_cell_title")
    if re.search(r"\b(nanostring|nCounter|RCC)\b", n, re.I):
        flags.add("targeted_title")
    if any("targeted_panel" in v["flags"] for v in gather[r["project"]].values()):
        flags.add("targeted_files")
    if any("mouse_feature_ids" in v["flags"] for v in gather[r["project"]].values()):
        flags.add("mouse_feature_ids")
    if any("variant_features" in v["flags"] for v in gather[r["project"]].values()):
        flags.add("variant_files")
    return flags


projs = []
pmap = {}
for p, r in projects.items():
    ref = set(geo[p] or ext[p])
    res = {k for k in gather[p] if gather[p][k]["category"] == "result"}
    union = set().union(*links[p].values())
    file_ids = set(per_file[p].values())
    best = choose(p, ref)
    nc = len(links[p].get(best, set()))
    risk = risk_annot(r)
    if len(ref) >= 2 and nc == len(ref):
        status = "one_matrix_all_ids"
    elif nc >= 2 and union == ref:
        status = "multi_matrix_all_ids"
    elif nc >= 2:
        status = "partial_matrix_ids"
    elif file_ids and file_ids == ref:
        status = "per_sample_ids"
    elif links[p]:
        status = "matrix_labels_unverified"
    elif per_file[p]:
        status = "partial_sample_files"
    else:
        status = "manual_format_or_summary"
    if r["source"] == "GEO":
        unit = "GSM"
    elif r["source"] == "ENA":
        unit = "run"
    elif r["source"] in ("DDBJ GEA", "ArrayExpress"):
        unit = "source_label"
    else:
        unit = "unknown"
    if not ref:
        risk.add("no_reference_ids")
    if r["source"] == "GEO" and len(ref) > 0 and not r["donor_codes"]:
        risk.add("no_GEO_donor_codes")
    if status == "manual_format_or_summary":
        risk.add("no_standard_matrix_detected")
    if r["source"] == "GEO" and len({v["platform"] for v in geo[p].values()}) > 1:
        risk.add("multiple_platforms")
    if r["source"] == "GEO" and any(
        (set((v["qc_flags"] or "").split("|")) & {"model_review", "pool_review", "dual_channel"})
        for v in geo[p].values()
    ):
        risk.add("review_samples")
    stats = dict(
        project=p,
        modality=r["modality"],
        source=r["source"],
        disease_ids=r["disease_ids"],
        alignment=status,
        reference_unit=unit,
        n_reference_ids=len(ref),
        n_matrix_candidates=len(links[p]),
        best_matrix_n_ids=nc,
        all_matrices_n_ids=len(union),
        sample_file_n_ids=len(file_ids),
        best_file=best or "",
        best_name=files[best]["name"] if best else "",
        best_scale_hint=gather[p][best]["scale_hint"] if best else "",
        n_files=len(gather[p]),
        n_result_files=len(res),
        n_single_tables=len(per_file[p]),
        n_GEO_donor_codes=r["donor_codes"],
        n_projects_in_block=r["block_projects"],
        review_stage=r["review_stage"],
        risk_flags=uniq(risk),
        source_registry_flags=r["review_flags"],
        platforms=uniq(x["platform"] for x in geo[p].values()),
        file_classes=uniq(x["class"] for x in gather[p].values()),
        block_id=r["block_id"],
        title=r["title"],
    )
    projs.append(stats)
    pmap[p] = stats
save("projects.tsv", projs)
print("project status", Counter((r["modality"], r["alignment"]) for r in projs))


def fieldvalue(x, pat):
    vals = []
    for line in json.loads(x["characteristics_json"] or "[]"):
        key, _, val = line.partition(":")
        if re.search(pat, key.lower().strip()) and val.strip().lower() not in (
            "",
            "na",
            "n/a",
            "none",
            "unknown",
            "not available",
            "not applicable",
        ):
            vals.append(val.strip())
    return uniq(vals)


def sep_status(A, B):
    a, b = set(A) - {""}, set(B) - {""}
    if not (a or b):
        return "not_identified"
    if "" in A or "" in B:
        return "incomplete"
    if not (a & b):
        return "disjoint"
    if len(a | b) == 1:
        return "one_level"
    if a == b:
        return "shared_levels"
    return "partial_overlap"


def tissue_flags(group):
    return [
        fieldvalue(
            x,
            r"^(?:(?:sample|rna|array|seq|sequencing|library|processing|chip)[ _-]?)?batch(?:[ _-]?(?:number|id|no))?$|^plate(?: id)?$",
        )
        for x in group
    ]


def details(group):
    return [
        fieldvalue(
            x,
            r"^(?:cell type|cell type surface markers|flow sort selection|sort purification strategy|sorted cells|cell population)$",
        )
        for x in group
    ]


def labelset(items):
    return {item["sample_id"] for item in items}


def idcount(items):
    return len({item["subject_key"] for item in items if item["subject_key"]})


def analyze(t):
    p, d, tissue = t["project"], t["disease_id"], t["tissue"]
    r = pmap[p]
    clue = f"{p}|{d}|{tissue}"
    pool = [
        x
        for x in geo[p].values()
        if x["tissue"] == tissue
        and x["review_state"] != "hold"
        and "shared_gsm" not in (x["flags"] or "")
    ]
    a = [x for x in pool if x["group_label"] == "case" and x["disease_id"] == d]
    b = [x for x in pool if x["group_label"] == "healthy_label"]
    assert (len(a), len(b), idcount(a), idcount(b)) == (
        t["case_gsm"],
        t["healthy_label_gsm"],
        t["n_case_codes"],
        t["n_healthy_codes"],
    ), clue
    ids = labelset(a + b)
    k = choose(p, ids)
    candidate = links[p].get(k, set())
    un = set().union(*links[p].values())
    per = set(per_file[p].values())
    fref = files.get(k, {})
    idx = {(x["sample_id"]): x for x in col_by_file[p, k]}
    linkedA = len(candidate & labelset(a))
    linkedB = len(candidate & labelset(b))
    nlinks = linkedA + linkedB
    if nlinks == len(ids):
        alignment = "one_matrix_all_ids"
    elif un >= ids:
        alignment = "multi_matrix_all_ids"
    elif per >= ids:
        alignment = "per_sample_ids"
    elif nlinks > 0:
        alignment = "partial_matrix_ids"
    elif links[p]:
        alignment = "matrix_labels_unverified"
    elif per & ids:
        alignment = "partial_sample_files"
    else:
        alignment = "manual_format_or_summary"
    ba = tissue_flags(a)
    bb = tissue_flags(b)
    batch = sep_status(ba, bb)
    ca = details(a)
    cb = details(b)
    cell = sep_status(ca, cb)
    pa = [x["platform"] or "" for x in a]
    pb = [x["platform"] or "" for x in b]
    plat = sep_status(pa, pb)
    sa = [x["sex"] or "" for x in a]
    sb = [x["sex"] or "" for x in b]
    sex = sep_status(sa, sb)
    tx = sum(bool(x["treatment_raw"] or x["time_raw"]) for x in a + b)
    risk = set(r["risk_flags"].split("|")) - {""}
    if not k:
        risk.add("no_matrix_candidate")
    if alignment != "one_matrix_all_ids":
        risk.add("resolve_matrix_mapping")
    if nlinks and any(not idx[s]["numeric_preview"] for s in candidate & ids):
        risk.add("check_preview_values")
    if t["n_unmapped"]:
        risk.add("donor_ids_missing")
    if t["n_shared_codes"]:
        risk.add("same_code_both_groups")
    if t["n_repeats"]:
        risk.add("repeated_codes")
    if min(t["case_gsm"], t["healthy_label_gsm"]) < 3:
        risk.add("small_groups")
    if tx:
        risk.add("timing_or_exposure_text")
    if batch == "disjoint":
        risk.add("batch_group_confounded")
    if cell == "disjoint":
        risk.add("different_cell_labels")
    if plat == "disjoint":
        risk.add("platform_group_confounded")
    if sex == "disjoint":
        risk.add("sex_group_confounded")
    if len(set(ca + cb) - {""}) > 1:
        risk.add("multiple_cell_labels")
    if "targeted_files" in risk or "targeted_title" in risk:
        risk.add("separate_targeted")
    if d == "08.01" or d == "08.02":
        if p == "GEO/GSE173078":
            risk.add("same_specimens_across_omics")
    if t["triage"] == "check_project_first":
        risk.add("check_project_first")
    if (
        "model_or_perturbation_title" in risk
        or "oncology_title" in risk
        or "verify_population" in risk
        or "animal_title" in risk
        or "mouse_feature_ids" in risk
        or "microbial_title" in risk
    ):
        queue = "population_review"
    elif risk & {
        "platform_group_confounded",
        "batch_group_confounded",
        "sex_group_confounded",
        "different_cell_labels",
    }:
        queue = "confounding_review"
    elif "overlap_block" in risk or "verify_shared_controls" in risk:
        queue = "overlap_review"
    elif "longitudinal_pilot" in risk:
        queue = "paired_pilot"
    elif "separate_targeted" in risk or risk & {
        "check_RNA_class",
        "variant_files",
        "single_cell_title",
    }:
        queue = "assay_review"
    elif "resolve_matrix_mapping" in risk or "check_preview_values" in risk:
        queue = "resolve_matrix"
    elif "donor_ids_missing" in risk:
        queue = "donor_review"
    elif t["triage"] != "review_design_first" or tx > 0 or "multiple_cell_labels" in risk:
        queue = "review_design"
    else:
        queue = "priority_manual_review"
    for label, group, bs, cs in [("case", a, ba, ca), ("healthy_label", b, bb, cb)]:
        for o, bt, ct in zip(group, bs, cs):
            sid = o["sample_id"]
            assigned = idx.get(sid, {})
            members.append(
                dict(
                    contrast_key=clue,
                    project=p,
                    disease_id=d,
                    tissue=tissue,
                    sample_id=sid,
                    group_label=label,
                    subject_key=o["subject_key"],
                    platform=o["platform"],
                    batch_label=bt,
                    cell_label=ct,
                    selected_matrix=k if assigned else "",
                    column_1based=assigned.get("data_col_1based"),
                    numeric_preview=assigned.get("numeric_preview"),
                    linked_to_other_matrix=int(sid in un and not assigned),
                    sample_table_present=int(sid in per),
                )
            )
    return dict(
        contrast_key=clue,
        project=p,
        disease_id=d,
        tissue=tissue,
        modality=r["modality"],
        queue=queue,
        source_registry_triage=t["triage"],
        alignment=alignment,
        case_gsm=len(a),
        healthy_label_gsm=len(b),
        n_case_codes=t["n_case_codes"],
        n_healthy_codes=t["n_healthy_codes"],
        n_unmapped=t["n_unmapped"],
        n_repeats=t["n_repeats"],
        n_shared_codes=t["n_shared_codes"],
        n_timing_or_exposure_text=tx,
        linked_case=linkedA,
        linked_healthy=linkedB,
        n_all_matrix_links=len(ids & un),
        n_sample_file_links=len(ids & per),
        n_numeric_preview=sum(idx[s]["numeric_preview"] for s in ids & candidate),
        platform=uniq(pa + pb),
        platform_balance=plat,
        n_batches=len(set(ba + bb) - {""}),
        n_with_batch=sum(bool(x) for x in ba + bb),
        batch_balance=batch,
        n_cell_labels=len(set(ca + cb) - {""}),
        cell_balance=cell,
        n_with_age=sum(bool(x["age_raw"]) for x in a + b),
        n_with_sex=sum(bool(x["sex"]) for x in a + b),
        sex_balance=sex,
        risk_flags=uniq(risk),
        best_file=k,
        best_name=fref.get("name"),
        scale_hint=gather[p].get(k, {}).get("scale_hint"),
        block_id=r["block_id"],
    )


col_by_file = defaultdict(list)
for link in col:
    col_by_file[link["project"], link["file_id"]].append(link)
members = []
contrasts = []
clues = []
for t in rows(
    "select t.*,q.modalities from contrast_triage t join project_qc q using(project) order by t.project,t.disease_id,t.tissue"
):
    p = t["project"]
    is_bulk = p in projects
    if is_bulk:
        contrasts.append(analyze(t))
    clues.append(
        dict(
            project=p,
            disease_id=t["disease_id"],
            tissue=t["tissue"],
            modalities=t["modalities"],
            in_scope=int(is_bulk),
            queue=contrasts[-1]["queue"] if is_bulk else "other_modality",
        )
    )
save("contrast_scope.tsv", clues)
save("contrasts.tsv", contrasts)
save("contrast_members.tsv.gz", members)
assert len(members) == sum(x["case_gsm"] + x["healthy_label_gsm"] for x in contrasts)
assert (
    len(col)
    == len({(x["project"], x["file_id"], x["sample_id"]) for x in col})
    == len({(x["project"], x["file_id"], x["data_col_1based"]) for x in col})
)
assert all(
    r["linked_case"] <= r["case_gsm"] and r["linked_healthy"] <= r["healthy_label_gsm"]
    for r in contrasts
)
assert len(keys) == len(projects)
assert len(ff) == len(files) == len(set(q["file_id"] for q in ff))
assert len(pf) == sum(len(a) for a in keys.values())
assert set(
    (x["file_id"], x["data_col_1based"])
    for x in col
    if x["match_type"] in ("paired_index", "oral_index")
) == set(manual)


def counts(what, attr):
    return dict(sorted(Counter(w[attr] for w in what).items()))


def summary(pr, objects, slices, columns):
    g = [q for q in pr if q["source"] == "GEO"]
    locked = [q for q in columns if q["assay_candidate"]]
    return dict(
        projects=len(pr),
        sources=counts(pr, "source"),
        project_alignments=counts(pr, "alignment"),
        distinct_objects=len(objects),
        result_files=sum(x["category"] == "result" for x in objects),
        annotations=sum(x["category"] == "annotation" for x in objects),
        bytes=sum(x["bytes"] for x in objects),
        file_types=counts(objects, "class"),
        n_geo_project_gsm=sum(q["n_reference_ids"] for q in g),
        n_geo_gsm=len({s for q in g for s in geo[q["project"]]}),
        n_geo_projects=len(g),
        n_geo_project_gsm_in_matrices=sum(q["all_matrices_n_ids"] for q in g),
        n_geo_gsm_in_matrices=len(
            {x["sample_id"] for x in locked if x["project"].startswith("GEO/")}
        ),
        n_column_links=len(columns),
        n_matrix_column_links=len(locked),
        n_matrix_numeric_links=sum(x["numeric_preview"] for x in locked),
        n_contrasts=len(slices),
        n_contrast_projects=len({x["project"] for x in slices}),
        n_contrast_diseases=len({x["disease_id"] for x in slices}),
        n_contrasts_3_each=sum(min(x["case_gsm"], x["healthy_label_gsm"]) >= 3 for x in slices),
        contrast_alignment=counts(slices, "alignment"),
        contrast_queue=counts(slices, "queue"),
        batch=counts(slices, "batch_balance"),
    )


with DB.open("rb") as src:
    digest = hashlib.file_digest(src, "sha256").hexdigest()
out = {
    "source_registry_db_sha256": digest,
    "source_registry_contrast_total": len(clues),
    "all": summary(projs, ff, contrasts, col),
}
for modal in sorted(set(v["modality"] for v in projs)):
    out[modal] = summary(
        *[[x for x in sub if x["modality"] == modal] for sub in (projs, ff, contrasts)],
        [x for x in col if projects[x["project"]]["modality"] == modal],
    )
(R / "summary.json").write_text(json.dumps(out, indent=2, ensure_ascii=False) + "\n")
print(out["all"])
# Tidy per-group audit. Distinct GSM counts for each contrast and observed metadata stratum.
strata = defaultdict(list)
for x in members:
    k = (
        x["contrast_key"],
        x["project"],
        x["disease_id"],
        x["tissue"],
        x["group_label"],
        x["platform"],
        x["batch_label"],
        x["cell_label"],
    )
    strata[k].append(x)
summary_groups = []
for key, ss in sorted(strata.items(), key=lambda v: tuple(str(x) for x in v[0])):
    assert len({x["sample_id"] for x in ss}) == len(ss)
    summary_groups.append(
        dict(
            zip(
                "contrast_key project disease_id tissue group_label platform batch_label cell_label".split(),
                key,
            ),
            n_gsm=len(ss),
            n_with_subject_key=sum(bool(x["subject_key"]) for x in ss),
            n_distinct_codes=len({x["subject_key"] for x in ss if x["subject_key"]}),
            n_mapped_columns=sum(bool(x["selected_matrix"]) for x in ss),
        )
    )
save("batch_groups.tsv", summary_groups)
assert sum(x["n_gsm"] for x in summary_groups) == len(members)
