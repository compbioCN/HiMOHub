"""Create a normalized accession-, file-, evidence- and observation-level registry.
Matches are explicit candidate relationships, never a cross-study person identifier."""

from pathlib import Path
import csv, gzip, sys, os, collections, re, json, hashlib, importlib.util

ROOT = Path(__file__).resolve().parents[1]
T = ROOT / "tables"
spec = importlib.util.spec_from_file_location("geolabel", ROOT / "scripts" / "03_geo.py")
geo = importlib.util.module_from_spec(spec)
spec.loader.exec_module(geo)
csv.field_size_limit(32 * 1024**2)


def read(n):
    p = T / (n + ".tsv")
    with p.open("r") if p.exists() else gzip.open(str(p) + ".gz", "rt") as f:
        yield from csv.DictReader(f, delimiter="\t")


def index(table, k="file_id"):
    return {r[k]: r for r in read(table)}


def write(name, cols, items):
    p = T / (name + ".tsv")
    with p.open("w") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(cols.split())
        w.writerows(items)


def UID(k, *args):
    return k + "_" + hashlib.sha256(json.dumps(args, ensure_ascii=False).encode()).hexdigest()[:24]


def joined(parts):
    return "|".join(sorted({k for k in parts if k}))


M = index("manifest")
P = index("probes")
A = index("corrections")
H = index("h5_inventory")
X = index("mtx_qc")
S = index("studies", "project")
L = list(read("links"))
G = index("geo_projects", "project")
assert M.keys() == P.keys()
projfiles = collections.defaultdict(set)
bypath = collections.defaultdict(set)
for l in L:
    if not l["disease_id"]:
        continue
    p = l["project"]
    projfiles[p].add(l["file_id"])
    for t in l["modality"].split("+"):
        bypath[p, l["disease_id"], t].add(l["file_id"])
assert S.keys() == projfiles.keys()
# Keep original paths, a relocatable relative path for every new copy and explicit decision reasons.
F = {}
file_data = []
groups = collections.defaultdict(set)
for k, x in M.items():
    v = P[k]
    c = A.get(k, {})
    h = H.get(k, {})
    m = X.get(k, {})
    ff = set()
    action = "screened"
    if v["state"] not in ("ok", "review"):
        action = "defer"
        ff.add(v["state"])
    elif v["state"] == "review" and c.get("outcome") not in ("verified", "normalized"):
        action = "hold_format"
        ff.add(v["notes"])
    elif h.get("status") == "review" or m.get("check_result") == "empty_or_bad_header":
        action = "hold_structure"
    elif h.get("species_hint") == "mouse" or m.get("reference_hint") == "mouse":
        action = "exclude_mouse"
    elif "all_nonprimary" in h.get("flags", ""):
        action = "reuse_only"
    elif h.get("species_hint") in ("mixed", "other") or "mouse" in m.get("reference_hint", ""):
        action = "review_species"
    elif m and m["check_result"] != "dimensions_match":
        action = "review_mtx"
    elif any(s in h.get("flags", "") for s in ("oncology_labels", "contains_nonprimary")):
        action = "subset_review"
    if h:
        ff.update(h["flags"].split("|"))
    if m:
        ff.add(m["check_result"])
    if c:
        ff.add(c["action"])
    if (m.get("reference_hint") or h.get("species_hint")) == "mouse":
        ff.add("mouse")
    if action == "screened" and x["category"] == "annotation":
        action = "annotation"
    if v["sha256_local"]:
        groups[v["sha256_local"]].add(k)
    F[k] = dict(action=action, flags=joined(ff))
    file_data.append(
        [
            k,
            action,
            joined(ff),
            c.get("relative_path", ""),
            v["detected"],
            x["category"],
            x["projects"],
            x["name"],
            x["path"],
        ]
    )
write(
    "file_index",
    "file_id disposition flags normalized_relative source_format category projects name original_path",
    file_data,
)
write(
    "content_matches",
    "sha256 file_id n_files category project_tags bytes",
    [
        [d, k, len(files), M[k]["category"], M[k]["projects"], M[k]["expected_bytes"]]
        for d, files in sorted(groups.items())
        if len(files) > 1
        for k in sorted(files)
    ],
)
write(
    "project_modalities",
    "project disease_id modality files result_files screened_result_files pending_files",
    [
        [
            p,
            d,
            t,
            len(a),
            sum(M[k]["category"] == "result" for k in a),
            sum(F[k]["action"] == "screened" for k in a),
            sum(F[k]["action"] == "defer" for k in a),
        ]
        for (p, d, t), a in sorted(bypath.items())
    ],
)
# Conservative split guards, distinct from a claim of cohort identity.
parent = {p: p for p in S}


def find(p):
    while p != parent[p]:
        parent[p] = parent[parent[p]]
        p = parent[p]
    return p


def connect(a, b):
    pa, pb = sorted([find(a), find(b)])
    parent[pb] = pa


for r in read("overlap_pairs"):
    if r["level"] in ("shared_record", "linked_source"):
        connect(r["project_a"], r["project_b"])
encode = [p for p, r in S.items() if "encode_assays" in r["review_flags"]]
for p in encode:
    connect(encode[0], p)
membership = collections.defaultdict(list)
for p in sorted(S):
    membership[find(p)].append(p)
splitmap = {p: (UID("block", *v), len(v)) for v in membership.values() for p in v}
write(
    "split_guard",
    "project block_id n_project_ids rationale",
    [
        [
            p,
            *splitmap[p],
            ("source_overlap_review" if splitmap[p][1] > 1 else "no_strong_link_found"),
        ]
        for p in sorted(S)
    ],
)
# Registry links use project-specific ID spaces, not global person IDs.
pairs = {(x["project"], x["sample_id"]): x for x in read("paired_visits")}
pair_alias = {}
for r in (x for name in ("geo_samples", "public_observations") for x in read(name)):
    pair = pairs.get((r["project"], r["sample_id"]))
    if pair and r["donor_id"]:
        alias = (r["project"], r["donor_id"])
        assert pair_alias.setdefault(alias, pair["subject_key"]) == pair["subject_key"]
tallies = collections.defaultdict(collections.Counter)
nonhuman = collections.defaultdict(set)
for r in read("study_organism_review"):
    if r["action"] == "exclude_human_host":
        nonhuman[r["project"]].add(r["file_id"])
samplekeys = set()
seenpairs = set()
geo_comp = collections.defaultdict(lambda: collections.defaultdict(set))


def clean_id(id):
    if re.fullmatch(
        r"na|n/a|none|null|unknown|missing|not available|unassigned|anonymous|pooled|pool|mixed|not applicable|-|not reported",
        id.strip(),
        re.I,
    ):
        return ""
    return id.strip()


def label(p, v):
    tags = S[p]["disease_ids"].split("|")
    return geo.classify(p.split("/", 1)[1], tags, {"disease": v})[2:]


def obs():
    for source in ("geo_samples", "public_observations", "h5_observations"):
        for lineno, r in enumerate(read(source), 2):
            key = r["file_id"]
            for p in (
                M[key]["projects"].split("|") if source == "h5_observations" else [r["project"]]
            ):
                assert p in S
                flags = set()
                u = ""
                org = ""
                n = ""
                case = ""
                tissue = ""
                drug = ""
                response = ""
                sex = ""
                age = ""
                tt = ""
                days = ""
                ch = ""
                if source == "geo_samples":
                    unit = "gsm"
                    sid = r["sample_id"]
                    raw_id = r["donor_id"]
                    org = r["organism"]
                    tissue = r["tissue"]
                    dd = r["disease_id"]
                    case = r["group_label"]
                    drug = r["treatment"]
                    response = r["response"]
                    sex = r["sex"]
                    age = r["age_raw"]
                    tt = r["time_state"]
                    days = r["time_days"]
                    flags.update(r["qc_flags"].split("|"))
                    if org != "Homo sapiens":
                        flags.add("species_review")
                else:
                    if source == "public_observations":
                        unit = r["unit"]
                        sid = r["sample_id"]
                        raw_id = r["donor_id"]
                        org = r["organism"]
                        v = r["disease_raw"]
                        t = r["tissue_raw"]
                        tr = r["treatment_raw"]
                        tv = r["time_raw"]
                        u = r["time_unit"]
                        age = r["age_raw"]
                        sex = {"m": "M", "f": "F", "male": "M", "female": "F"}.get(
                            r["sex_raw"].lower(), ""
                        )
                        response = geo.response(r["response_raw"])
                        flags.update(r["qc_flags"].split("|"))
                        if r["response_raw"].lower() == "not responder":
                            response = "non_responder"
                    else:
                        unit = "cell_group"
                        sid = r["sample"]
                        raw_id = r["donor"]
                        org = H[key]["species_hint"]
                        v = r["disease"]
                        t = r["tissue"]
                        tr = r["treatment"]
                        tv = r["visit"]
                        n = r["observations"]
                        flags.update(r["group_flags"].split("|"))
                        flags.add("aggregate_not_sample")
                        if r["primary"].lower() == "false":
                            flags.add("non_primary")
                    if org.lower() not in ("homo sapiens", "human"):
                        flags.add("species_review" if org else "species_unspecified")
                    tissue = geo.tissue_name(t)
                    dd, case = label(p, v)
                    tt, days = geo.times("visit", (tv + " " + u).strip())
                    if geo.DRUG.fullmatch(tr.lower()):
                        drug = tr.lower()
                if not sid:
                    flags.add("sample_id_missing")
                did = clean_id(raw_id)
                pair = pairs.get((p, sid))
                if pair:
                    subject = pair["subject_key"]
                    seenpairs.add((p, sid))
                    drug = pair["treatment"]
                    response = pair["response"] or response
                    flags.add("paired_index")
                else:
                    subject = UID("s", p, source, did) if did else ""
                    if source != "h5_observations" and (p, did) in pair_alias:
                        subject = pair_alias[p, did]
                if not subject:
                    flags.add("donor_unresolved")
                if not tissue:
                    flags.add("tissue_unmapped")
                if not case:
                    flags.add("group_unresolved")
                if case == "other_neoplasm":
                    flags.add("non_target_review")
                if F[key]["action"] not in ("screened", "annotation"):
                    flags.add("file_hold")
                broad = bool(
                    flags
                    & {
                        "species_review",
                        "non_target_review",
                        "file_hold",
                        "pool_review",
                        "model_review",
                        "dual_channel",
                        "non_primary",
                        "oncology",
                        "multiple_conditions",
                    }
                )
                if broad:
                    step = "hold"
                elif pair:
                    step = "paired_index"
                elif unit == "cell_group":
                    step = "aggregated"
                elif not subject or not tissue or not case or "species_unspecified" in flags:
                    step = "incomplete"
                else:
                    step = "candidate"
                tally = tallies[p]
                tally["records"] += 1
                tally[step] += 1
                if unit == "gsm" and not broad and tissue and case and "shared_gsm" not in flags:
                    geo_comp[p, tissue][dd if case == "case" else case].add(sid)
                rid = UID("obs", source, p, key, lineno)
                assert rid not in samplekeys
                samplekeys.add(rid)
                yield [
                    rid,
                    p,
                    key,
                    source,
                    lineno,
                    unit,
                    sid,
                    subject,
                    org,
                    dd,
                    case,
                    tissue,
                    sex,
                    age,
                    tt,
                    days,
                    drug,
                    response,
                    n,
                    step,
                    joined(flags),
                ]


with gzip.open(T / "observations.tsv.gz", "wt", compresslevel=3) as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(
        "obs_id project file_id source_table source_row unit sample_id subject_key organism disease_id group_label tissue sex age_raw time_state time_days treatment response aggregated_cells review_state flags".split()
    )
    w.writerows(obs())
assert set(pairs) == seenpairs, (len(pairs), len(seenpairs))
comp = []
for (p, t), v in sorted(geo_comp.items()):
    if not v.get("healthy_label"):
        continue
    for d in sorted(k for k in v if re.fullmatch(r"[0-9]{2}[.][0-9]{2}", k)):
        comp.append(
            [
                p,
                d,
                t,
                len(v[d]),
                len(v["healthy_label"]),
                splitmap[p][0],
                int(len(v[d]) >= 3 and len(v["healthy_label"]) >= 3),
            ]
        )
write(
    "geo_contrast_leads",
    "project disease_id tissue case_gsm healthy_label_gsm block_id both_at_least_3_gsm",
    comp,
)
totals = []
for p in sorted(S):
    a = projfiles[p]
    s = S[p]
    g = G.get(p, {})
    c = collections.Counter(F[k]["action"] for k in a)
    risk = set(s["review_flags"].split("|"))
    risk.discard("")
    if p in nonhuman:
        risk.add("nonhuman_records")
    if splitmap[p][1] > 1:
        risk.add("split_guard")
    if not tallies[p]["records"] and s["study_class"] == "patient_associated":
        risk.add("no_structured_observations")
    if any(
        k
        in (
            "exclude_mouse",
            "hold_structure",
            "review_species",
            "review_mtx",
            "reuse_only",
            "subset_review",
            "hold_format",
        )
        for k in c
    ):
        risk.add("file_review")
    if c["defer"]:
        risk.add("pending")
    if s["study_class"] == "genetic_summary":
        stage = "genetic_summary"
    elif "encode_assays" in risk:
        stage = "assay_collection"
    elif not c["screened"]:
        stage = "no_screened_result"
    elif tallies[p]["paired_index"]:
        stage = "paired_pilot"
    elif risk & {
        "file_review",
        "nonhuman_records",
        "mixed_organism_label",
        "oncology_title",
        "model_or_stimulation_title",
        "pooling_title",
        "secondary_cells",
    }:
        stage = "scope_review"
    elif splitmap[p][1] > 1:
        stage = "overlap_review"
    elif not tallies[p]["records"]:
        stage = "metadata_review"
    else:
        stage = "design_review"
    totals.append(
        [
            p,
            s["study_class"],
            stage,
            s["disease_ids"],
            s["modalities"],
            len(a),
            c["screened"],
            c["defer"],
            c["exclude_mouse"],
            c["hold_structure"],
            splitmap[p][0],
            splitmap[p][1],
            g.get("n_gsm", ""),
            g.get("n_donor_codes", ""),
            g.get("n_shared_gsm", ""),
            tallies[p]["records"],
            tallies[p]["paired_index"],
            joined(risk),
            s["title"],
            s["study_url"],
        ]
    )
write(
    "project_qc",
    "project study_class review_stage disease_ids modalities files screened_results deferred mouse_files structural_holds block_id block_projects gsm donor_codes shared_gsm observation_rows paired_rows review_flags title study_url",
    totals,
)
print(
    "sources",
    len(tallies),
    "obs",
    len(samplekeys),
    "paired",
    len(seenpairs),
    "contrast leads",
    len(comp),
)
print(
    collections.Counter(r[2] for r in totals), collections.Counter(x["action"] for x in F.values())
)
print(
    "split groups", sum(len(v) > 1 for v in membership.values()), max(map(len, membership.values()))
)
# Shortlist the conservative subset with observed donor labels on BOTH sides.
# Count subject labels, not samples. A subject seen on both sides prevents prioritization.
units = collections.defaultdict(lambda: collections.defaultdict(list))
for o in read("observations"):
    if o["unit"] != "gsm" or o["review_state"] == "hold" or "shared_gsm" in o["flags"]:
        continue
    if o["group_label"] == "case" and re.fullmatch("[0-9]{2}[.][0-9]{2}", o["disease_id"]):
        cls = o["disease_id"]
    elif o["group_label"] == "healthy_label":
        cls = "healthy_label"
    else:
        continue
    units[o["project"], o["tissue"]][cls].append(
        (o["sample_id"], o["subject_key"], o["treatment"], o["time_state"])
    )
next_stage = {r[0]: r[2] for r in totals}
tiers = []
for p, d, t, n1, n2, block, limit in comp:
    a = units[p, t][d]
    b = units[p, t]["healthy_label"]
    assert len(a) == n1 and len(b) == n2
    ids1 = {x[1] for x in a if x[1]}
    ids2 = {x[1] for x in b if x[1]}
    nmiss = sum(not x[1] for x in a + b)
    overlap = len(ids1 & ids2)
    nrep = len(a) + len(b) - nmiss - len(ids1) - len(ids2)
    tx = sum(bool(x[2] or x[3]) for x in a + b)
    if next_stage[p] != "design_review":
        note = "check_project_first"
    elif not limit:
        note = "small_groups"
    elif overlap:
        note = "overlap_labels"
    elif nmiss:
        note = "incomplete_donor_labels"
    elif min(len(ids1), len(ids2)) < 3:
        note = "few_donor_labels"
    elif nrep or tx:
        note = "review_visits"
    else:
        note = "review_design_first"
    tiers.append([p, d, t, n1, n2, len(ids1), len(ids2), nmiss, overlap, nrep, tx, note, block])
write(
    "contrast_triage",
    "project disease_id tissue case_gsm healthy_label_gsm n_case_codes n_healthy_codes n_unmapped n_shared_codes n_repeats n_time_or_drug triage block_id",
    tiers,
)
print(collections.Counter(x[-2] for x in tiers))
