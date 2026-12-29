"""Build GEO sample metadata for registry. Public GEO metadata only. No expression matrices loaded."""

import csv, gzip, io, json, os, re, sys, argparse, unicodedata
from collections import Counter, defaultdict
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor

ROOT = Path(__file__).resolve().parents[1]
T = ROOT / "tables"
CACHE = ROOT / "logs" / "geo_header.jsonl.gz"


def records(name):
    with (T / name).open(encoding="utf8", newline="") as f:
        yield from csv.DictReader(f, delimiter="\t")


def dump(row):
    return json.dumps(row, ensure_ascii=False, separators=(",", ":"))


def write(name, keys, rows):
    keys = keys.split()
    fn = gzip.open if name.endswith(".gz") else open
    with fn(T / name, "wt", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(keys)
        for row in rows:
            w.writerow(
                [
                    str(row.get(k, ""))
                    .replace("\t", " ")
                    .replace("\n", " ")
                    .replace("\r", " ")
                    .replace("\x00", "")
                    for k in keys
                ]
            )


def read_header(r):
    entry = dict(
        project=r["projects"],
        file_id=r["file_id"],
        matrix=r["name"],
        category=r["category"],
        headers=defaultdict(list),
        issue=[],
    )
    h = entry["headers"]
    try:
        if Path(r["path"]).stat().st_size != int(r["expected_bytes"]):
            raise ValueError("size")
        with gzip.open(r["path"], "rb") as g:
            for raw in g:
                if raw.startswith(b"!series_matrix_table_begin"):
                    entry["matrix_header"] = next(
                        csv.reader([g.readline().decode("utf-8", "replace")], delimiter="\t")
                    )[1:]
                    break
                k = raw.partition(b"\t")[0].decode("ascii", "ignore")
                if k not in {
                    "!Sample_title",
                    "!Sample_geo_accession",
                    "!Sample_organism_ch1",
                    "!Sample_platform_id",
                    "!Sample_source_name_ch1",
                    "!Sample_characteristics_ch1",
                    "!Sample_characteristics_ch2",
                    "!Sample_channel_count",
                    "!Sample_relation",
                    "!Series_geo_accession",
                    "!Series_pubmed_id",
                    "!Series_title",
                    "!Series_relation",
                    "!Series_sample_id",
                }:
                    continue
                try:
                    line = raw.decode("utf-8")
                except UnicodeDecodeError:
                    line = raw.decode("cp1252", "replace")
                    entry["issue"].append("secondary_encoding")
                values = next(csv.reader([line.rstrip("\r\n")], delimiter="\t"))[1:]
                h[k[1:]].append(values)
            else:
                entry["issue"].append("no_table_start")
        ids = h.get("Sample_geo_accession", [[]])[0]
        if not ids or not all(re.fullmatch(r"GSM\d+", id) for id in ids):
            entry["issue"].append("invalid_accession")
        if len(ids) != len(set(ids)):
            entry["issue"].append("repeated_gsm")
        if entry.get("matrix_header", []) != ids:
            entry["issue"].append("matrix_header_mismatch")
        if h.get("Series_geo_accession", [[""]])[0][0] != r["projects"].split("/")[-1]:
            entry["issue"].append("gse_mismatch")
        for key, lines in h.items():
            if key.startswith("Sample_") and any(len(line) != len(ids) for line in lines):
                entry["issue"].append("width_" + key)
    except Exception as e:
        entry["issue"].append("parse_error_" + type(e).__name__ + str(e)[:40])
    entry["issue"] = sorted(set(entry["issue"]))
    entry.pop("matrix_header", None)
    return entry


def extract():
    csv.field_size_limit(10000000)
    targets = [
        r
        for r in records("manifest.tsv")
        if r["projects"].startswith("GEO/") and "series_matrix" in r["name"].lower()
    ]
    assert len(targets) > 0 and all("|" not in r["projects"] for r in targets)
    tmp = CACHE.with_suffix(".tmp")
    with (
        ThreadPoolExecutor(max_workers=8) as ex,
        gzip.open(tmp, "wt", encoding="utf-8", compresslevel=2) as f,
    ):
        errors = Counter()
        total = 0
        for j, r in enumerate(ex.map(read_header, targets), 1):
            f.write(dump(r) + "\n")
            errors.update(r["issue"])
            total += len(r["headers"].get("Sample_geo_accession", [[]])[0])
            if j % 500 == 0:
                print("Headers", j, "samples", total, "issues", errors, flush=True)
    os.replace(tmp, CACHE)
    print("Headers", len(targets), "samples", total, "issues", errors, flush=True)


def headers():
    with gzip.open(CACHE, "rt") as f:
        for row in f:
            yield json.loads(row)


def clean(x):
    return re.sub(r"\s+", " ", x).strip()


def key(x):
    return clean(x.lower().replace("_", " ").replace("–", "-").replace("’", "'"))


def usable(x):
    return key(x) not in (
        "",
        "-",
        "--",
        ".",
        "na",
        "n/a",
        "n.a.",
        "unknown",
        "not available",
        "not applicable",
        "not specified",
        "not provided",
        "not reported",
        "not determined",
        "nan",
        "null",
        "missing",
        "not known",
        "not collected",
    )


def lookup(d, keys):
    for k in keys:
        v = d.get(k, "")
        if v and usable(v):
            return k, v
    return "", ""


def join(vals):
    return "|".join(sorted(set(x for x in vals if x)))


def parse(cells):
    data = {}
    for value in cells:
        if not value:
            continue
        for entry in re.split(r";\s*(?=[A-Za-z_][\w ]{0,30}:)", value):
            k, c, v = entry.partition(":")
            k = key(k)
            if c and v.strip() and not usable(data.get(k, "")):
                data[k] = clean(v)
    return data


# Disease names are matched only against explicit sample descriptors, never inferred from GSE membership.
terms = {
    "01.01": r"rheumatoid arth(?:ri|iri)tis|rheumatoid arthritis|ra",
    "01.02": r"systemic lupus erythematosus|sle",
    "01.03": r"ankylosing spondylitis|axial spondyloarthritis|axspa",
    "01.04": r"sj[oö]gren(?:'s|s)?(?: disease| syndrome)?|pss",
    "01.05": r"systemic sclerosis|scleroderma|ssc",
    "01.06": r"polymyositis",
    "01.07": r"dermatomyositis",
    "01.08": r"beh[cç]et(?:'s|s)?",
    "01.09": r"psoriatic arthritis|psa",
    "01.10": r"gout",
    "01.11": r"still.s disease|aosd|sjia",
    "01.12": r"anca.associated vasculitis|aav(?:-gn)?",
    "02.01": r"crohn(?:'s|s)?|cd",
    "02.02": r"ulcerative colitis|uc",
    "02.03": r"chronic gastritis",
    "02.04": r"autoimmune hepatitis|aih",
    "02.05": r"primary biliary (?:cholangitis|cirrhosis)|pbc",
    "02.06": r"steatohepatitis|mash|nash",
    "02.07": r"acute pancreatitis",
    "02.08": r"chronic pancreatitis",
    "02.09": r"c[o]?eliac disease",
    "03.01": r"asthma|asthmatic",
    "03.02": r"copd|chronic obstructive (?:pulmonary|lung) disease",
    "03.03": r"idiopathic pulmonary fibrosis|ipf",
    "03.04": r"cystic fibrosis|cf",
    "03.05": r"rhinitis",
    "03.06": r"(?:rhino)?sinusitis|crs(?:snp|wnp)?",
    "04.01": r"multiple sclerosis|rrms|spms|ppms|ms",
    "04.02": r"neuromyelitis optica|nmosd|nmo",
    "04.03": r"alzheimer(?:'s|s)?|ad",
    "04.04": r"parkinson(?:'s|s)?|pd",
    "04.05": r"guillain.barr[eé]|gbs",
    "05.01": r"atherosclero(?:sis|tic)",
    "05.02": r"myocarditis",
    "05.03": r"t2d[m]?|type (?:ii|2) diabetes",
    "05.04": r"obes(?:ity|e)",
    "06.01": r"psoriasis|pso",
    "06.02": r"atopic (?:dermatitis|eczema)|ad",
    "06.03": r"vitiligo",
    "06.04": r"acne",
    "06.05": r"pemphigus",
    "06.06": r"hidradenitis suppurativa|hs",
    "07.01": r"iga nephropathy|igan",
    "07.02": r"lupus nephritis|ln",
    "07.03": r"anti-gbm",
    "07.04": r"interstitial cystitis|bladder pain syndrome",
    "07.05": r"endometriosis",
    "07.06": r"prostatitis",
    "08.01": r"(?<!apical )(?<!periapical )periodontitis|periodontal disease|pd",
    "08.02": r"gingivitis",
    "08.03": r"peri-?implantitis",
    "08.04": r"oral lichen planus|olp",
    "08.05": r"recurrent aphthous stomatitis",
    "08.06": r"mucous membrane pemphigoid",
    "08.07": r"oral submucous fibrosis|osmf",
    "08.08": r"oral candidiasis",
    "08.09": r"pulpitis",
    "08.10": r"(?:peri)?apical periodontitis",
    "09.01": r"sepsis|septic ?shock",
    "09.02": r"macrophage activation syndrome",
}
terms = {k: re.compile(r"\b(?:" + v + r")\b") for k, v in terms.items()}
DKEY = (
    "disease",
    "disease state",
    "disease status",
    "diagnosis",
    "patient diagnosis",
    "subject diagnosis",
    "subject status",
    "disease group",
    "health state",
    "health status",
    "health condition",
    "patient status",
    "patient group",
    "subject group",
    "phenotype",
    "group",
    "sample group",
    "condition",
    "status",
)
DID = "donor id|subject id|patient id|individual id|patientid|subjectid|donorid|individualid|patientuid|patient number|donor number|subject number|donor identifier|patient identifier|subject identifier|subject identity|participant id|participant number|patient id no.|patient id#|patients id nr|individual|patient|subject|donor|donors|participant".split(
    "|"
)
TKEY = "tissue|tissue type|tissue source|organ|organism part|tissue origin|sample tissue|anatomical site|biopsy site|sample source|source tissue|rna source".split(
    "|"
)
TIME = "visit|timepoint|time point|time-point|time|collection timepoint|treatment day|sampling time|day|time point (visit)|visit time|before or after first infliximab treatment".split(
    "|"
)
TRKEY = "biologic|drug|agent|biologic treatment|drug treatment|treatment (biological)|treatment arm|treatment group|treatment|therapy|disease-modifying therapy|treatment (q2w=once in 2 weeks; q4w=once in 4 weeks)".split(
    "|"
)
DRUG = re.compile(
    r"^(adalimumab|infliximab|golimumab|certolizumab|etanercept|ustekinumab|secukinumab|canakinumab|dupilumab|ixekizumab|rituximab|tocilizumab|vedolizumab|abatacept|anifrolumab|cyclophosphamide|methotrexate|baricitinib|tofacitinib|omalizumab|placebo)\b"
)
TISSUES = [
    (n, re.compile(p))
    for n, p in [
        ("gingival_crevicular_fluid", r"gingival crevicular fluid|\bgcf\b"),
        ("dental_plaque", r"(?:dental|subgingival|periodontal) plaque"),
        ("periodontal_ligament", r"periodontal ligament"),
        ("gingiva", r"gingiv|gigival|\bgum\b"),
        ("periodontal_tissue", r"periodontal tissue"),
        ("buccal_mucosa", r"buccal"),
        ("oral_mucosa", r"oral mucosa"),
        ("salivary_gland", r"salivary gland|parotid"),
        ("saliva", r"saliva\b"),
        ("synovial_fluid", r"synovial fluid"),
        ("synovium", r"synovium|synovial (?:tissue|membrane|biops)"),
        ("PBMC", r"\bpbmcs?\b|peripheral blood mononuclear"),
        ("whole_blood", r"whole blood"),
        ("blood", r"\bblood\b"),
        ("blood_plasma", r"^(?:plasma|blood plasma)$"),
        ("serum", r"\bserum\b"),
        ("bone_marrow", r"bone marrow"),
        ("BAL", r"bronchoalveolar lavage|^bal$"),
        ("lung", r"\blungs?\b|pulmonary"),
        ("sputum", r"sputum"),
        ("nasal", r"nasal|nose|sinonasal"),
        ("airway", r"airway|bronchial"),
        ("skin", r"\bskin\b|epiderm|dermal|dermis"),
        ("rectum", r"rectal|rectum"),
        ("ileum", r"ileum|ileal"),
        ("colon", r"\bcolon\b|colonic"),
        ("duodenum", r"duoden"),
        ("intestine", r"intestinal|intestine|\bgut\b"),
        ("liver", r"liver|hepatic"),
        ("kidney", r"kidney|renal|glomerul"),
        ("adipose", r"adipose|omental fat|subcutaneous fat"),
        ("CSF", r"cerebrospinal fluid|\bcsf\b"),
        ("brain", r"brain|hippocamp|cortex|cortical|substantia nigra|cerebell"),
        ("endometrium", r"endometr"),
        ("muscle", r"\bmuscle\b"),
        ("stool", r"\bstool\b|feces|faeces|fecal"),
        ("urine", r"\burine\b"),
        ("artery", r"carotid|aorta|arterial|artery"),
        ("heart", r"heart|myocard"),
        ("pancreas", r"pancrea"),
    ]
]


def tissue_name(t):
    v = key(t)
    return next((s for s, p in TISSUES if p.search(v)), "")


def times(k, v):
    t = key(v)
    if t in ("baseline", "bl", "baseline (m0)", "screening/baseline"):
        return ("baseline", "0")
    if re.fullmatch(r"(?:pre|before)(?:[ -]?(?:treatment|therapy|first infliximab treatment))?", t):
        return ("pre", "")
    if re.fullmatch(r"(?:post|after)(?:[ -]?(?:treatment|therapy|first infliximab treatment))?", t):
        return ("post", "")
    m = re.fullmatch(r"(?:follow-up on |dose \d+ on )?(week|wk|w|day|d|h|hr|hour)s?\s*(-?\d+)", t)
    if m:
        unit, num = m.groups()
    else:
        m = re.fullmatch(r"(-?\d+)\s*(week|wk|w|day|d|h|hr|hour)s?", t)
        if m:
            num, unit = m.groups()
        elif k in ("day", "treatment day") and t.isdigit():
            num, unit = t, "day"
        else:
            return ("", "")
    x = int(num) * (7 if unit.startswith("w") else (1 / 24 if unit.startswith("h") else 1))
    return ("offset", f"{x:.8g}")


def response(v):
    v = key(v)
    if v in ("yes", "y", "responder", "response", "r", "r - responder", "anti-tnf responder"):
        return "responder"
    if v in (
        "no",
        "n",
        "non-responder",
        "non responder",
        "no response",
        "noresponse",
        "nonresponder",
        "nr",
        "nr - non-responder",
        "anti-tnf non-responder",
    ):
        return "non_responder"
    if v in ("mod-responder", "moderate", "moderate responder", "eular moderate-responder"):
        return "moderate"
    if v in ("complete response", "partial response"):
        return v.replace(" ", "_")
    return ""


def donor(p, title, d):
    if p == "GSE198520" and re.fullmatch("[a-z]+_[0-9]+_(pre|post)", title):
        return "title:paired_biopsy", title.rsplit("_", 1)[0]
    if p in ("GSE16134", "GSE10334", "GSE6751", "GSE294615", "GSE299738"):
        m = re.search(r"\bpatient\s+(P?\d+)\b", title, re.I)
        if m:
            return "title:patient", m[1]
    for k in DID:
        v = d.get(k, "")
        if not usable(v) or re.search(
            r"pool|unknown|multiple|combin|mixture|mixed|\band\b", v, re.I
        ):
            continue
        if (
            re.fullmatch(
                r"(?:patient|subject|donor|id|individual|participant)?[ .#_:-]*[a-z0-9]+(?:[._-][a-z0-9]+)*",
                v,
                re.I,
            )
            and len(v) < 41
            and re.search(r"\d", v)
        ):
            return k, v
    return "", ""


def candidate(p, title):
    if p in ("GSE173078", "GSE173081"):
        return re.search(r"^AC\d+", title)
    if p == "GSE164241":
        return re.search(r"^(?:BM|GM|PD)(\d+)", title)
    if p == "GSE296447":
        return re.search(r", (P\d+),", title)
    if p == "GSE23586":
        return re.search(r"_(CP\d+)$", title)
    if p == "GSE174609":
        return re.search(r"^(?:Pre|Post)(\d+)$", title)
    return None


def classify(p, tags, d):
    dk, dv = lookup(d, DKEY)
    if p in ("GSE10334", "GSE16134"):
        dk = "gingival tissue phenotype"
        dv = d.get(dk, "")
        return (
            dk,
            dv,
            "",
            "affected_site"
            if dv.startswith("Diseased")
            else "reference_site"
            if dv.startswith("Healthy")
            else "",
        )
    if p == "GSE54710":
        dk = "condition"
        dv = d.get(dk, "")
        return dk, dv, "", {"Control": "reference_site", "Affected": "affected_site"}.get(dv, "")
    if p == "GSE189022":
        dk = "periondontitis"
        dv = d.get(dk, "")
        return (
            dk,
            dv,
            "08.01" if dv == "positive" else "",
            {"positive": "case", "negative": "comparator"}.get(dv, ""),
        )
    v = key(dv)
    if re.fullmatch(
        r"(?:healthy|healthy adult|healthy volunteer|healthy controls?|healthy individuals?|healthy donors?|healthy subjects?|healthy pediatric|healthy control subjects?|hc|health|periodontally healthy)(?: \(hc\))?",
        v,
    ):
        return dk, dv, "", "healthy_label"
    if re.fullmatch(
        r"(?:controls?|ctrl|normal|normal controls?|normal donors?|normal control donor|non.?ibd(?: controls?)?|asymptomatic controls?|smoker controls?|disease controls?)",
        v,
    ):
        return dk, dv, "", "comparator"
    if v in ("case", "patient", "affected", "diseased", "diseased donor", "disease"):
        return dk, dv, "", "case_untyped"
    if re.search(
        r"\b(?:no|without|non|not|negative|control|controls|family history of|healthy|normal)\b|\bnon(?:asthmatic|copd|diabetic|obese|lesional)\b",
        v,
    ):
        return dk, dv, "", ""
    if re.search(
        r"cancer|tumor|tumour|carcinoma|leukemia|lymphoma|melanoma|glioma|nsclc|sarcoma|neoplasm", v
    ):
        return dk, dv, "", "other_neoplasm"
    if p in ("GSE164241", "GSE243173") and "lad1" in v:
        return dk, dv, "", "special_subgroup"
    found = join(x for x in tags if terms[x].search(v))
    return dk, dv, found, "case" if found else ""


def norm(r, i, tags, shared):
    p = r["project"].split("/")[-1]
    h = r["headers"]

    def vals(k):
        return [line[i] for line in h.get("Sample_" + k, []) if i < len(line) and line[i]]

    def first(k):
        return next(iter(vals(k)), "")

    sid = first("geo_accession")
    title = first("title")
    src = first("source_name_ch1")
    org = first("organism_ch1")
    cs = vals("characteristics_ch1")
    d = parse(cs)
    flags = []
    if sid in shared:
        flags.append("shared_gsm")
    if first("channel_count") != "1":
        flags.append("dual_channel")
    if org != "Homo sapiens":
        flags.append("species_review")
    if re.search(r"\bpool(?:ed|s|ing)?\b", title + " " + src + " " + " ".join(cs), re.I):
        flags.append("pool_review")
    if re.search(
        r"\b(?:cell line|cell-line|organoids?|in vitro|ex vivo|cultured|culture)\b",
        title + " " + src + " " + " ".join(cs),
        re.I,
    ):
        flags.append("model_review")
    if len(tags) > 1:
        flags.append("multi_disease_project")
    donor_k, did = donor(p, title, d)
    hint = candidate(p, title)
    hint = (hint.group(1) if hint.groups() else hint.group(0)) if hint else ""
    if hint:
        flags.append("title_code_review")
    if "pool_review" in flags:
        did = donor_k = ""
    tissue_k, tiss = lookup(d, TKEY)
    cell = lookup(
        d, ["cell type", "cell population", "celltype", "cell subset", "cell type (sorted)"]
    )[1]
    if not tiss:
        tissue_k, tiss = "source_name_ch1", src
    tname = tissue_name(tiss)
    if not tname and (x := tissue_name(src)):
        tname = x
        tissue_k = "source_name_ch1"
        tiss = src
    if not tname and re.search(r"pbmc|peripheral blood mononuclear", cell, re.I):
        tname = "PBMC"
        tissue_k = "cell_type"
        tiss = cell
    dk, dv, ds, group = classify(p, tags, d)
    if group == "other_neoplasm":
        flags.append("non_target_review")
    if not group:
        flags.append("group_unresolved")
    if not did:
        flags.append("donor_unresolved")
    if not tname:
        flags.append("tissue_unmapped")
    tk, tv = lookup(d, TIME)
    state, days = times(tk, tv)
    trk, tr = lookup(d, TRKEY)
    treatment = ""
    if key(tr) in ("pbo", "all placebo"):
        treatment = "placebo"
    elif key(tr) in ("none", "untreated", "no study intervention"):
        treatment = "none_reported"
    elif (m := DRUG.search(key(tr))) and not re.search(r"[+/]|\band\b|\bthen\b", tr, re.I):
        treatment = m[1]
    rk, rv = lookup(
        d,
        [
            x
            for x in d
            if re.search(r"response|responder", x)
            and not re.search(r"previous|duration|prior|time to|non.responder|history|weeks? to", x)
        ],
    )
    if not rk and re.search(r"responder", d.get("status", ""), re.I):
        rk, rv = "status", d["status"]
    rr = response(rv)
    if p == "GSE107865":
        rk = "status (time " + d.get("status time", "") + ")"
    rawsex = lookup(d, ["sex", "gender", "biological sex"])[1]
    sex = {"m": "M", "male": "M", "female": "F", "f": "F"}.get(key(rawsex), "")
    ag = lookup(d, ["age", "age (years)", "age (yrs)", "age (y)", "patient age", "age range"])[1]
    relations = " ".join(vals("relation"))
    return dict(
        project=r["project"],
        file_id=r["file_id"],
        sample_id=sid,
        platform=first("platform_id"),
        title=title,
        source_name=src,
        organism=org,
        biosample=join(re.findall(r"\bSAM[NDE][A-Z]*\d+\b", relations)),
        sra_experiment=join(re.findall(r"\b[SED]RX\d+\b", relations)),
        tissue_raw=tiss,
        tissue=tname,
        tissue_field=tissue_k,
        cell_type_raw=cell,
        donor_id=did,
        donor_field=donor_k,
        title_code_candidate=hint,
        disease_raw=dv,
        disease_field=dk,
        disease_id=ds,
        group_label=group,
        time_raw=tv,
        time_field=tk,
        time_state=state,
        time_days=days,
        treatment_raw=tr,
        treatment_field=trk,
        treatment=treatment,
        response_raw=rv,
        response_field=rk,
        response=rr,
        sex=sex,
        age_raw=ag,
        qc_flags=join(flags),
        characteristics_json=dump(cs),
        channel2_json=dump(vals("characteristics_ch2")) if first("channel_count") != "1" else "",
    )


sample_columns = "project file_id sample_id platform title source_name organism biosample sra_experiment tissue_raw tissue tissue_field cell_type_raw donor_id donor_field title_code_candidate disease_raw disease_field disease_id group_label time_raw time_field time_state time_days treatment_raw treatment_field treatment response_raw response_field response sex age_raw qc_flags characteristics_json channel2_json"


def transform():
    info = defaultdict(set)
    projects = defaultdict(list)
    shared = defaultdict(set)
    fout = []
    for row in records("links.tsv"):
        if row["project"].startswith("GEO/GSE"):
            info[row["project"]].add(row["disease_id"])
    assert set(terms) == set(x["disease_id"] for x in records("diseases.tsv"))
    for r in headers():
        h = r["headers"]
        p = r["project"]
        ids = h.get("Sample_geo_accession", [[]])[0]
        for id in ids:
            shared[id].add(p)
        rel = " ".join(sum(h.get("Series_relation", []), []))
        fout.append(
            dict(
                project=p,
                file_id=r["file_id"],
                matrix=r["matrix"],
                category=r["category"],
                sample_rows=len(ids),
                issues=join(r["issue"]),
                pmids=join(sum(h.get("Series_pubmed_id", []), [])),
                super_series=join(re.findall(r"SubSeries of: (GSE\d+)", rel)),
                bioproject=join(re.findall(r"PRJ\w{2}\d+", rel)),
            )
        )
    shared = {k: v for k, v in shared.items() if len(v) > 1}
    write(
        "geo_files.tsv",
        "project file_id matrix category sample_rows issues pmids super_series bioproject",
        fout,
    )
    write(
        "geo_shared.tsv",
        "sample_id n_projects projects",
        (dict(sample_id=k, n_projects=len(v), projects=join(v)) for k, v in sorted(shared.items())),
    )

    def samples():
        counts = Counter()
        qc = Counter()
        seen = set()
        for r in headers():
            p = r["project"]
            if any(x != "secondary_encoding" for x in r["issue"]):
                continue
            for i, sid in enumerate(r["headers"]["Sample_geo_accession"][0]):
                if (p, sid) in seen:
                    raise ValueError("Repeated GSE/GSM detected, resolve first")
                seen.add((p, sid))
                x = norm(r, i, info[p], shared)
                projects[p].append(
                    tuple(
                        x[k]
                        for k in "donor_id group_label tissue time_raw treatment response disease_id".split()
                    )
                )
                qc.update(x["qc_flags"].split("|"))
                counts.update(k for k in x if x[k])
                yield x
        print("fields", counts, "\nflags", qc, flush=True)

    write("geo_samples.tsv.gz", sample_columns, samples())
    ps = []
    for p in sorted(info):
        rs = projects[p]
        ids = defaultdict(set)
        for donor, g, t, time, tx, repl, ds in rs:
            if donor:
                ids[donor].add(time)
        gs = Counter(k[1] for k in rs)
        ps.append(
            dict(
                project=p,
                n_gsm=len(rs),
                n_shared_gsm=sum(p in pp for pp in shared.values()),
                n_with_donor=sum(bool(r[0]) for r in rs),
                n_donor_codes=len(ids),
                n_repeated_time_codes=sum(len(times - {""}) >= 2 for times in ids.values()),
                n_tissue_mapped=sum(bool(r[2]) for r in rs),
                n_disease_mapped=sum(bool(r[6]) for r in rs),
                n_group_label=sum(bool(r[1]) for r in rs),
                n_time_raw=sum(bool(r[3]) for r in rs),
                n_treatment_label=sum(bool(r[4]) for r in rs),
                n_response_label=sum(bool(r[5]) for r in rs),
                n_candidate_neoplasm=gs["other_neoplasm"],
                groups_json=dump(gs),
            )
        )
    write(
        "geo_projects.tsv",
        "project n_gsm n_shared_gsm n_with_donor n_donor_codes n_repeated_time_codes n_tissue_mapped n_disease_mapped n_group_label n_time_raw n_treatment_label n_response_label n_candidate_neoplasm groups_json",
        ps,
    )
    print(
        "files/projects/samples/shared",
        len(fout),
        len(ps),
        sum(x["n_gsm"] for x in ps),
        len(shared),
        flush=True,
    )
    print({k: sum(r[k] > 0 for r in ps) for k in ps[0] if k.startswith("n_")}, flush=True)


def oral():
    notes = {
        "GSE10334": "同人受累与参考位点，按患者聚类。与 GSE16134 可能重叠，先核对样本来源。",
        "GSE16134": "同人受累与参考位点，按患者聚类。与 GSE10334 可能重叠，先核对样本来源。",
        "GSE54710": "患者内多位点，参考位点不能计作健康供者。核查是否复用了牙龈其他队列。",
        "GSE6751": "有患者编号和四个访视标签。时间点 4 的原始文字有矛盾，应对照论文再换算。",
        "GSE173078": "与 GSE173081 同属 GSE173082，AC 编号重合。核对跨平台复用，另分牙龈炎组。",
        "GSE173081": "与 GSE173078 同属 GSE173082，AC 编号重合。核对跨平台复用，另分牙龈炎组。",
        "GSE31568": "存在其他疾病及肿瘤，人工核对 18 个牙周炎标签和对照的可比性。",
        "GSE61741": "存在其他疾病及肿瘤，人工核对 18 个牙周炎标签和对照的可比性。",
        "GSE163633": "研究主题为肿瘤，暂不进入牙周炎病例分析，核查口腔对照来源。",
        "GSE164241": "仅牙龈参与同组织比较，颊黏膜和 LAD1 单列。8 份常规牙周炎标本的标题对应 5 个 PD 数字编码，核对论文后按供者汇总。",
        "GSE243173": "LAD1 相关病例单列，不与一般牙周炎直接合并。",
        "GSE174609": "治疗前后各 4 份及健康对照 4 份。Pre/Post 编号需核对后配对。",
        "GSE171213": "重症及治疗后单列，未核对患者对应关系前不作配对。",
        "GSE339403": "分口设计，不能将同一人口腔的两侧当作独立人群。",
        "GSE223924": "核对牙周炎与种植体周围炎的受试者对应关系。",
        "GSE106090": "区分种植体周围炎和牙周炎。核对重复编号。",
        "GSE296447": "ADT 与 GEX 为不同测量，按标本编号关联。",
        "GSE206621": "标题提示技术重复，先核对供者和切片号。",
        "GSE299838": "与 GSE297924 标题相同，检查单细胞和空间组学重叠供者。",
        "GSE297924": "与 GSE299838 标题相同，检查空间组学和单细胞重叠供者。",
        "GSE32159": "牙菌斑多位点，对照标签、患者编号及部位均需核查。",
        "GSE21929": "两平台，区分龈沟液、牙菌斑及配对复用。",
        "GSE59398": "体重正常与肥胖分层，不能将体重正常视作牙周健康。",
        "GSE79705": "部分健康位点来自牙周病患者，按位点和患者分层。",
    }
    pd = {
        x["project"]
        for x in records("links.tsv")
        if x["disease_id"] == "08.01" and x["project"].startswith("GEO/GSE")
    }
    groups = defaultdict(list)
    grp = defaultdict(lambda: defaultdict(set))
    coded = defaultdict(set)
    with gzip.open(T / "geo_samples.tsv.gz", "rt", encoding="utf-8") as f:
        for x in csv.DictReader(f, delimiter="\t"):
            p = x["project"]
            if p not in pd:
                continue
            groups[p].append(x)
            if x["donor_id"]:
                grp[p][x["donor_id"]].add(x["group_label"])
            if x["title_code_candidate"]:
                coded[p].add(x["title_code_candidate"])
    result = []
    for p in sorted(pd):
        rs = groups[p]
        s = p.split("/")[-1]
        result.append(
            dict(
                project=p,
                n_gsm=len(rs),
                n_pd_tag=sum("08.01" in x["disease_id"] for x in rs),
                n_healthy_label=sum(x["group_label"] == "healthy_label" for x in rs),
                n_comparator=sum(x["group_label"] == "comparator" for x in rs),
                n_affected_site=sum(x["group_label"] == "affected_site" for x in rs),
                n_reference_site=sum(x["group_label"] == "reference_site" for x in rs),
                n_donor_codes=len(grp[p]),
                n_codes_both_sites=sum(
                    {"affected_site", "reference_site"} <= v for v in grp[p].values()
                ),
                n_title_code_candidates=len(coded[p]),
                review_note=notes.get(s, "需按样本核对诊断、对照来源、组织和重复关系。"),
            )
        )
    write(
        "geo_periodontitis.tsv",
        "project n_gsm n_pd_tag n_healthy_label n_comparator n_affected_site n_reference_site n_donor_codes n_codes_both_sites n_title_code_candidates review_note",
        result,
    )
    assert set(groups) == pd
    print("periodontitis GEO studies", len(pd))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--use-header-cache", action="store_true", help="Only when input snapshot has not changed"
    )
    if not parser.parse_args().use_header_cache:
        extract()
    transform()
    oral()
