"""Public metadata tables. One source observation per record (not necessarily one person)."""

import csv, re, io, json, collections, gzip, zipfile, openpyxl as xl, hashlib, sys
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor

out = Path(__file__).resolve().parents[1] / "tables"
csv.field_size_limit(16 * 1024**2)
m = list(csv.DictReader((out / "manifest.tsv").open(), delimiter="\t"))


def clean(s):
    return re.sub(r"[\t\n\r]+", " ", str(s)).strip() if s is not None else ""


def norm(s):
    return re.sub("[^a-z0-9]+", "", clean(s).lower())


def good(v):
    return (
        clean(v)
        if clean(v).lower()
        not in {
            "n/a",
            "na",
            "none",
            "unknown",
            "not provided",
            "not available",
            "not applicable",
            "null",
            "-",
            "not reported",
            "missing",
            "unassigned",
            "pooled",
            "pool",
            "anonymous",
            "unspecified",
            "not collected",
            "not specified",
            "notapplicable",
        }
        else ""
    )


def parse(s):
    a = {}
    for p in s.split("|"):
        pair = re.split(";;|:|=", p, maxsplit=1)
        if len(pair) == 2:
            a[norm(pair[0])] = clean(pair[1])
    return a


def pick(d, *keys):
    return next((good(d[k]) for k in keys if k in d and good(d[k])), "")


def excel(x):
    return xl.load_workbook(
        io.BytesIO(Path(x["path"]).read_bytes()), data_only=True, read_only=True
    )


def rows(x):
    a = Path(x["path"]).read_bytes()
    if a[:2] == b"\x1f\x8b":
        a = gzip.decompress(a)
    return csv.reader(
        io.StringIO(a.decode("utf-8-sig", errors="replace")),
        delimiter="," if x["name"].lower().endswith("csv") else "\t",
    )


def get(x):
    file = x["name"]
    source = x["source"]
    proj = x["projects"]
    res = []
    donors = []

    def add(
        unit,
        lineno,
        sid,
        aid="",
        donor="",
        tissue="",
        disease="",
        time="",
        timeunit="",
        drug="",
        response="",
        sex="",
        age="",
        organism="",
        detail="",
        flags="",
    ):
        donor = good(donor)
        if not good(sid):
            flags += ";sample_id_missing"
        if re.search(r"[|;]", donor):
            donor = ""
            flags += ";multiple_donor_values"
        res.append(
            [
                proj,
                x["file_id"],
                lineno,
                unit,
                clean(sid),
                clean(aid),
                donor,
                clean(tissue),
                clean(disease),
                clean(time),
                clean(timeunit),
                clean(drug),
                clean(response),
                clean(sex),
                clean(age),
                clean(organism),
                clean(detail),
                flags.strip(";"),
            ]
        )

    try:
        if file.endswith(".sdrf.txt") or file.startswith("s_MTBLS") and file.endswith(".txt"):
            a = rows(x)
            heads = next(a)
            for j, vs in enumerate(a, 2):
                if not any(vs):
                    continue
                data = {}
                tu = ""
                keys = []
                last = ""
                derived = []
                for label, v in zip(heads, vs):
                    v = clean(v)
                    key = norm(
                        re.sub(
                            r"^(Characteristics|Factor\s*Value|Parameter Value)\s*\[(.*?)\]",
                            r"\2",
                            label,
                            flags=re.I,
                        )
                    )
                    if key == "unittimeunit" and last in ("time", "timepoint", "visit"):
                        tu = v
                    if "derivedarray" in key and v:
                        derived.append(v)
                    if good(v) and key not in data:
                        data[key] = v
                    last = key
                p = lambda *ks: pick(data, *ks)
                code = (
                    p("samplename", "sourcename")
                    if source == "MetaboLights"
                    else p("sourcename", "samplename")
                )
                add(
                    "study_sample" if source == "MetaboLights" else "sdrf_assay",
                    j,
                    code,
                    p("assayname", "extractname"),
                    p(
                        "individual",
                        "subjectid",
                        "donorid",
                        "patientid",
                        "subject",
                        "individualid",
                        "donor",
                    ),
                    p(
                        "organismpart",
                        "tissue",
                        "tissuetype",
                        "samplingsite",
                        "biosourcetype",
                        "sampletype",
                    ),
                    p("disease", "diseasestate", "diagnosis", "diseasegroup", "cohort", "group"),
                    p("time", "timepoint", "visit"),
                    tu,
                    p("drug", "treatment", "compound", "medication", "therapy"),
                    p("responsetotreatment", "response", "treatmentresponse"),
                    p("sex", "gender"),
                    p("age"),
                    p("organism"),
                    json.dumps(
                        {
                            "files": derived,
                            "pasi": p("psoriasisareaseverityindexpasi"),
                            "cell_type": p("celltype"),
                            "disease_stage": p("diseasestaging"),
                        },
                        ensure_ascii=False,
                    ),
                    "uneven_fields" if len(vs) != len(heads) else "",
                )
        elif source == "ENA":
            a = rows(x)
            heads = next(a)
            for j, vs in enumerate(a, 2):
                d = dict(zip(heads, vs))
                data = parse(d.get("sample_attributes", ""))
                p = lambda *ks: pick(data, *ks)
                add(
                    "sequencing_run",
                    j,
                    d.get("sample_acc"),
                    d.get("external_id"),
                    p("donorid", "individual", "subjectid", "patientid", "subject", "donor"),
                    p("tissue", "sourcename", "tissuetype", "bodypart"),
                    p("disease", "diseasestate", "condition", "diagnosis"),
                    p("time", "visit", "timepoint"),
                    "",
                    p("treatment", "drug"),
                    p("response"),
                    p("sex", "gender"),
                    p("age"),
                    p("organism"),
                    parse(d.get("experiment_attributes", "")).get("geoaccession", ""),
                )
        elif source == "Workbench":
            for j, v in enumerate(rows(x), 1):
                if not v or v[0].strip() != "SUBJECT_SAMPLE_FACTORS" or len(v) < 3:
                    continue
                d = parse("|".join(v[3:]))
                p = lambda *ks: pick(d, *ks)
                add(
                    "study_sample",
                    j,
                    v[2],
                    "",
                    v[1],
                    p("source", "sampletype", "tissue", "biofluid", "matrix"),
                    p(
                        "diseasegroup",
                        "disease",
                        "group",
                        "diseasestatus",
                        "diagnosis",
                        "condition",
                    ),
                    p("time", "timepoint", "visit"),
                    "",
                    p("drug", "treatment"),
                    p("response"),
                    p("sex", "gender"),
                    p("age"),
                    p("species"),
                )
        elif source == "HCA" and file == "cell_annotations_ColonicMesenchyme.xlsx":
            wb = excel(x)
            counts = collections.Counter()
            first = {}
            for j, rv in enumerate(wb.worksheets[0].iter_rows(min_row=2, values_only=True), 2):
                if len(rv) < 7 or not rv[2]:
                    continue
                key = tuple(rv[2:7])
                counts[key] += 1
                first.setdefault(key, j)
            for k, n in counts.items():
                donor, sex, age, disease, sid = k
                add(
                    "cell_suspension",
                    first[k],
                    sid,
                    donor=donor,
                    disease=disease,
                    sex=sex,
                    age=age,
                    detail="cells=" + str(n),
                    flags="aggregated_cell_annotations",
                )
            wb.close()
        elif source == "HCA" and file == "EMS83370-supplement-2.xlsx":
            wb = excel(x)
            for j, rv in enumerate(
                wb["Supplementary Table 1"].iter_rows(min_row=4, values_only=True), 4
            ):
                if len(rv) >= 5 and good(rv[0]) and good(rv[1]) and good(rv[3]):
                    add(
                        "supplement_record",
                        j,
                        rv[0],
                        tissue="brain " + clean(rv[3]),
                        disease=rv[4],
                        flags="tissue_block_not_donor",
                    )
            wb.close()
        elif source == "HCA":
            wb = excel(x)

            def sheet(name):
                ws = wb[name]
                it = ws.iter_rows(min_row=4, values_only=True)
                h = [clean(a) for a in next(it)]
                next(it)
                for j, row in enumerate(it, 6):
                    if any(row):
                        yield j, dict(zip(h, map(clean, row)))

            lookup = {}
            for j, data in sheet("Donor organism"):
                d = {
                    k.removeprefix("donor_organism."): v
                    for k, v in data.items()
                    if k.startswith("donor_organism.")
                }
                ident = d.get("biomaterial_core.biomaterial_id", "")
                row = [
                    ident,
                    d.get("uuid", ""),
                    pick(d, "genus_species.ontology_label", "genus_species.text"),
                    pick(d, "diseases.ontology_label", "diseases.text"),
                    d.get("sex", ""),
                    d.get("organism_age", ""),
                ]
                donors.append([proj, x["file_id"], j, *row])
                for k in [ident, d.get("uuid", "")]:
                    if k:
                        lookup[k] = row
            for j, data in sheet("Specimen from organism"):
                d = {
                    k.removeprefix("specimen_from_organism."): v
                    for k, v in data.items()
                    if k.startswith("specimen_from_organism.")
                }
                sid = pick(d, "biomaterial_core.biomaterial_id", "uuid")
                ids = [
                    v
                    for k, v in data.items()
                    if "donor_organism" in k
                    and ("biomaterial_core.biomaterial_id" in k or k.endswith("uuid"))
                    and v
                ]
                matches = {tuple(lookup[k]) for k in ids if k in lookup}
                multi = any("|" in a or ";" in a for a in ids)
                person, _, species, diag, sex, age = (
                    next(iter(matches)) if len(matches) == 1 and not multi else [""] * 6
                )
                add(
                    "specimen",
                    j,
                    sid,
                    d.get("uuid", ""),
                    person,
                    pick(d, "organ.ontology_label", "organ.text", "organ_parts.text"),
                    pick(d, "diseases.ontology_label", "diseases.text") or diag,
                    sex=sex,
                    age=age,
                    organism=pick(d, "genus_species.ontology_label", "genus_species.text")
                    or species,
                    detail=diag,
                    flags="" if person else "unresolved_donor_link",
                )
            wb.close()
        elif file in ["Expriment_design.csv", "exp_key.csv"]:
            it = rows(x)
            next(it)
            for j, v in enumerate(it, 2):
                if len(v) >= 3 and file.startswith("Expr"):
                    add("proteomics_sample", j, v[2], donor=v[0], tissue=v[1])
                elif len(v) >= 2:
                    add("proteomics_run", j, v[0], disease=v[1])
        elif file in [
            "Supplementary Spreadsheet 3.xlsx",
            "Patients_metadata.xlsx",
            "2477_2739_Sample_annotation.xlsx",
            "Table1.XLSX",
            "KEY_RA.xlsx",
        ]:
            wb = excel(x)
            sheet0 = wb.worksheets[0]
            it = sheet0.iter_rows(min_row=2 if file == "Table1.XLSX" else 1, values_only=True)
            names = [norm(n) for n in next(it)]
            for j, vs in enumerate(it, 3 if file == "Table1.XLSX" else 2):
                if not vs or not good(vs[0]):
                    continue
                data = dict(zip(names, vs))
                p = lambda *ks: pick(data, *ks)
                add(
                    "supplement_record",
                    j,
                    vs[0],
                    donor=p("patientcode"),
                    disease=p("disease", "patientgroup", "group"),
                    sex=p("sex", "sexfemalemale"),
                    age=p("age", "ageyears"),
                    detail=p("treatment", "treated"),
                    flags="row_unit_review",
                )
        else:
            return None
        return (
            res,
            donors,
            [
                proj,
                x["file_id"],
                file,
                len(res),
                len(donors),
                "parsed" if res else "no_sample_rows",
            ],
        )
    except Exception as e:
        return [], [], [proj, x["file_id"], file, 0, 0, "error " + str(e)[:180]]


target = [
    x
    for x in m
    if x["name"].endswith(".sdrf.txt")
    or x["name"].startswith(("s_MTBLS", "sra.sra."))
    or x["source"] == "Workbench"
    or x["source"] == "HCA"
    and x["name"].lower().endswith(".xlsx")
    or x["name"]
    in [
        "Expriment_design.csv",
        "exp_key.csv",
        "Supplementary Spreadsheet 3.xlsx",
        "Patients_metadata.xlsx",
        "2477_2739_Sample_annotation.xlsx",
        "Table1.XLSX",
        "KEY_RA.xlsx",
    ]
]
data = []
donors = []
logs = []
with ThreadPoolExecutor(5) as pool:
    for s in pool.map(get, target):
        if s is None:
            continue
        a, b, c = s
        data.extend(a)
        donors.extend(b)
        logs.append(c)


def save(name, cols, a):
    with (out / (name + ".tsv")).open("w") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(cols.split())
        w.writerows(a)


save(
    "public_observations",
    "project file_id line unit sample_id assay_id donor_id tissue_raw disease_raw time_raw time_unit treatment_raw response_raw sex_raw age_raw organism detail qc_flags",
    data,
)
save(
    "hca_donors", "project file_id line donor_id uuid organism disease_raw sex_raw age_raw", donors
)
save("public_parsing", "project file_id name observation_rows donor_rows status", logs)
print("projects", len({r[0] for r in data}), "rows", len(data), "donor rows", len(donors))
print(collections.Counter((r[3], bool(r[6])) for r in data))
print("sources", collections.Counter(r[0].split("/")[0] for r in data))
print("reports", collections.Counter(x[-1] for x in logs))
