"""Link public registry records to the selected manifest and detect reuse.
No cross-study patient joining. Columns are project identifiers, not participant IDs.
"""

from pathlib import Path
from collections import defaultdict, Counter
from itertools import combinations
import re, io, csv, gzip, zipfile, os, hashlib, unicodedata, json

os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
TAB = ROOT / "tables"
SRC = Path(os.getenv("HIMOHUB_SOURCE", ROOT.parent))
csv.field_size_limit(8 * 1024 * 1024)
z = zipfile.ZipFile(next(SRC.glob("HiMOHub_60病种*zip")))
x = zipfile.ZipFile(next(SRC.glob("HiMOHub_下载文件与*zip")))


def read(f, arc=None):
    stream = arc.open(f) if arc else (TAB / f).open("rb")
    if f.endswith(".gz"):
        stream = gzip.GzipFile(fileobj=stream)
    with io.TextIOWrapper(stream, encoding="utf-8-sig") as inp:
        yield from csv.DictReader(inp, delimiter="\t")


def norm(s):
    return re.sub(r"\s+", " ", str(s or "")).strip()


def write(f, fields, rows):
    with (TAB / f).open("w", encoding="utf8") as h:
        w = csv.writer(h, delimiter="\t", lineterminator="\n")
        w.writerow(fields.split())
        for r in rows:
            assert len(r) == len(fields.split()), (f, r[0])
            w.writerow([norm(v) for v in r])


def join(a, sep="|"):
    return sep.join(sorted({norm(v) for v in a if norm(v)}))


def clean_title(s):
    return re.sub(r"[\W_]+", " ", unicodedata.normalize("NFKC", s).casefold()).strip()


links = defaultdict(set)
files = defaultdict(set)
files_byproj = defaultdict(set)
for r in read("links.tsv"):
    if not r["disease_id"]:
        continue
    p = r["project"]
    links[p].update((r["disease_id"], m) for m in r["modality"].split("+"))
    files[r["file_id"]].add(p)
    files_byproj[p].add(r["file_id"])
ps = sorted(links)
manifest = {r["file_id"]: r for r in read("manifest.tsv")}
clinical = defaultdict(list)
for name in ["病例对象与病种对应.tsv", "遗传对象与病种对应.tsv"]:
    for r in read(name, x):
        p = r["来源"] + "/" + r["登录号/分析对象"]
        if (r["病种ID"], r["组学"]) in links.get(p, ()):
            r["evfile"] = name
            clinical[p].append(r)
for p in ps:
    assert {(r["病种ID"], r["组学"]) for r in clinical[p]} == links[p], p
print("matched", len(ps), sum(len(v) for v in clinical.values()))
geo = {
    r["accession"]: r
    for r in read("来源复核/GEO/geo_projects.tsv", z)
    if "GEO/" + r["accession"] in links
}
ae = {
    r["record_id"]: r
    for r in read("来源复核/单细胞与AE/ae_screening.tsv", z)
    if "ArrayExpress/" + r["record_id"] in links
}
pub = {
    r["pmid"]: r["doi"]
    for f in ["来源复核/其他/literature.tsv", "来源复核/其他/clinical_literature.tsv"]
    for r in read(f, z)
    if r["doi"] and r["pmid"]
}
aliases = defaultdict(set)
for r in read("07_跨库别名.tsv", z):
    p = r["来源"] + "/" + r["项目/对象"]
    if p in links:
        aliases[p].add(r["登记别名"])
for r in read("来源复核/GEO/geo_sra_relations.tsv", z):
    p = "GEO/" + r["accession"]
    if p in links:
        aliases[p].update([r["bioproject"], r["SRA_study"]])
gsm = defaultdict(set)
don = defaultdict(set)
bios = defaultdict(set)
for r in read("来源复核/GEO/geo_gsm_metadata.tsv.gz", z):
    p = "GEO/" + r["accession"]
    if p in links:
        gsm[p].add(r["GSM"])
        don[p].update(re.findall(r"\bENCDO[A-Z0-9]{6}\b", r["characteristics"]))
        bios[p].update(re.findall(r"\bENCBS[A-Z0-9]{6}\b", r["characteristics"]))
print("GEO loaded", len(gsm))
orgreview = []
observation_org = defaultdict(set)
biosample = defaultdict(set)
sourced = defaultdict(set)
for source_table in ["geo_samples.tsv.gz", "hca_donors.tsv", "public_observations.tsv"]:
    for rec in read(source_table):
        p = rec["project"]
        if p not in links:
            continue
        org = norm(rec["organism"])
        if source_table == "geo_samples.tsv.gz":
            gsm[p].add(rec["sample_id"])
            biosample[p].update(re.findall(r"\bSAM[NDE][A-Z]*[0-9]+\b", rec["biosample"]))
        if not org:
            continue
        observation_org[p].add(org)
        sourced[p].add(source_table.split(".")[0])
        if org.lower() in ("homo sapiens", "human"):
            continue
        if org.lower() in ("synthetic construct", "blank sample"):
            action = "control_only"
        elif org.lower() in (
            "mus musculus",
            "lactobacillus acidophilus",
            "bifidobacterium animalis subsp. lactis",
        ):
            action = "exclude_human_host"
        elif "human gut" in org.lower():
            action = "microbiome_only"
        else:
            action = "check_manually"
        orgreview.append(
            [
                p,
                rec["file_id"],
                source_table,
                rec.get("sample_id") or rec.get("donor_id"),
                org,
                action,
                rec.get("line", ""),
            ]
        )
write(
    "study_organism_review.tsv",
    "project file_id source_table record_id organism action source_line",
    sorted(orgreview),
)
print("organism records", Counter((r[2], r[5]) for r in orgreview))

ev = []
rows = {}
flags = defaultdict(set)
groups = defaultdict(set)


def grp(p, what, keys):
    for key in keys:
        if key:
            groups[what, key].add(p)


def yes(t, regex):
    return bool(re.search(regex, t, re.I))


def sample_unit(unit):
    for token, tag in [
        ("GSM", "GSM"),
        ("Source Name", "source_name"),
        ("source name", "source_name"),
        ("BioSample", "biosample"),
        ("标本", "specimen"),
        ("访视", "visits_or_samples"),
        ("供者", "donors_including_controls"),
        ("sample", "samples"),
        ("Sample", "samples"),
        ("区域", "regions"),
        ("样本", "repository_samples"),
    ]:
        if token in unit:
            return tag
    return "see_source"


patterns = {
    "drug_named": r"\b(?:infliximab|adalimumab|certolizumab|ustekinumab|golimumab|etanercept|abatacept|methotrexate|dupilumab|rituximab|vedolizumab|tocilizumab|secukinumab|tofacitinib|anti[ -]?TNF|JAK inhibitor)\b",
    "treatment": r"\b(?:therapy|therapies|treatment|medication|therapeutic|placebo|randomized|randomised|treated|biologics?)\b|治疗|用药",
    "response": r"\b(?:(?:non[- ]?)?responders?|non[- ]?response|therapeutic response|treatment response)\b|应答",
    "time_or_followup": r"\b(?:longitudinal|follow[ -]?up|before and after|pre[- ]?treatment|post[- ]?treatment|time course|time points?|baseline|weeks? [0-9]+|[0-9]+ weeks?)\b|基线|随访|治疗前后",
    "activity": r"\b(?:remission|relapse|flare|severity|disease activity|PASI)\b|复发|缓解|活动度",
}
for p in ps:
    src, acc = p.split("/", 1)
    evs = clinical[p]
    g = geo.get(acc, {})
    a = ae.get(acc, {})
    study_class = (
        "genetic_summary"
        if all(r["证据状态"] == "疾病遗传汇总文件" for r in evs)
        else "patient_associated"
    )
    checks = []
    for r in evs:
        level = r["病例核验方式"]
        check = (
            "summary"
            if study_class == "genetic_summary"
            else "curated"
            if level.startswith(("人工", "独立"))
            else "registry"
        )
        checks.append(check)
        ev.append(
            [
                p,
                r["病种ID"],
                r["病种"],
                r["组学"],
                check,
                level,
                r["证据状态"],
                r["样本数或登记数"],
                sample_unit(r["计量单位及范围"]) if r["样本数或登记数"] else "",
                r["计量单位及范围"],
                r["已知病例供者数（见说明）"],
                r["病例细胞/观测"],
                r["病例或样本证据"],
                r["设计/复核备注"],
                r["项目/说明链接"],
                r["来源别名"],
                r["evfile"],
            ]
        )
    title = g.get("title") or evs[0]["题名"]
    urls = g.get("official_record") or evs[0]["项目/说明链接"]
    fl = flags[p]
    if title == acc or len(title) < 6:
        fl.add("sparse_title")
    org = g.get("organism") or a.get("organism", "")
    orgbase = "GEO_registry" if g and org else "AE_registry" if a and org else "not_recorded"
    if not org and observation_org[p]:
        org = "; ".join(sorted(observation_org[p]))
        orgbase = join(sourced[p])
    if org:
        if not yes(org, r"Homo sapiens|human"):
            fl.add("verify_human_source")
        elif org.lower() not in ("homo sapiens", "human"):
            fl.add("mixed_organism_label")
    dd = {d for d, m in links[p]}
    mods = {m for d, m in links[p]}
    if len(dd) > 1:
        fl.add("multiple_disease_labels")
    if len(mods) > 1:
        fl.add("multiple_modalities")
    if src == "GEO" and acc not in geo:
        fl.add("no_geo_project_row")
    if src == "GEO" and p not in gsm:
        fl.add("no_archived_gsm")
    if src == "CELLxGENE" and any(yes(r["设计/复核备注"], r"primary=0\b") for r in evs):
        fl.add("secondary_cells")
    if src == "CELLxGENE":
        grp(p, "cellxgene_collection", [urls])
    if study_class == "patient_associated":
        if yes(
            title,
            r"\b(?:tumou?r|malignan\w+|cancer|carcinoma|lymphoma|leuk[ae]+mia|melanoma|neoplasm\w*|metastatic|OSCC)\b|肿瘤|癌症",
        ):
            fl.add("oncology_title")
        if yes(
            title,
            r"\b(?:in vitro|ex vivo|cell lines?|murine|mice|mouse|xenograft|organoid\w*|cell culture\w*|cultured|iPSCs?|stimulat(?:ed|ion)|stimuli)\b",
        ):
            fl.add("model_or_stimulation_title")
        if yes(title, r"\b(?:pooled|pooling|mixed samples?)\b"):
            fl.add("pooling_title")
        if any(
            yes(
                r["设计/复核备注"],
                r"既往AMP|新数据与复用|共病另列|同一批供者|复用部分|检查取材或供者重叠",
            )
            for r in evs
        ):
            fl.add("reuse_note")
        if any(
            yes(r["设计/复核备注"], r"病人内有健康位点|健康位点也取自病例|患者内健康") for r in evs
        ):
            fl.add("within_case_reference")
        if g.get("registered_GSMs", "").isdigit() and int(g["registered_GSMs"]) <= 2:
            fl.add("at_most_2_gsm")
    if don[p]:
        fl.add("encode_assays")
    notes = " ".join([title, g.get("summary", "")] + [r["病例或样本证据"] for r in evs])
    hints = (
        [k for k, pat in patterns.items() if yes(notes, pat)]
        if study_class != "genetic_summary"
        else []
    )
    if src == "GWAS Catalog":
        pm = {r["来源别名"] for r in evs if re.fullmatch(r"\d{6,9}", r["来源别名"])}
    else:
        pm = set(re.findall(r"\b\d{6,9}\b", g.get("pubmeds", "")))
    doi = {pub[v].lower() for v in pm if v in pub}
    for match in re.findall(r"10\.\d{4,9}/[^\s#|?]+", acc):
        doi.add(match.lower())
    alt = aliases[p] | {g.get("bioproject", "")}
    for r in evs:
        alt.update(re.split(r"\s*;\s*|\s*\|\s*", r["来源别名"]))
    alt = {
        v
        for v in alt
        if v and not v.isdigit() and v != "not yet curated" and not v.startswith("SAM")
    }
    bp = {w for v in alt | {acc} for w in re.findall(r"\bPRJ[A-Z]+\d+\b", v)}
    other = {
        w
        for v in alt | {acc}
        for w in re.findall(r"\b(?:GSE|[SED]RP|E-MTAB-|E-GEAD-|PXD|MSV|CRA|OMIX|phs)\d+\b", v)
    }
    if acc.startswith(("PXD", "MSV")):
        other.add(acc)
    grp(p, "bioproject", bp)
    grp(p, "external_id", other)
    grp(p, "publication_pmid", pm)
    grp(p, "publication_doi", doi)
    grp(p, "biosample", biosample[p])
    grp(p, "encode_donor", don[p])
    grp(p, "encode_biosample", bios[p])
    grp(p, "gsm", gsm[p])
    if study_class != "genetic_summary" and len(clean_title(title)) >= 30:
        grp(p, "same_title", [clean_title(title)])
    if "ibdverse" in (p + " " + title).lower():
        grp(p, "named_resource", ["IBDverse"])
    if study_class == "genetic_summary":
        den = "Study-specific summary statistics, not individual patient records"
    else:
        den = join([r["计量单位及范围"] for r in evs]) or "See study_evidence.tsv"
    rows[p] = [
        p,
        src,
        acc,
        title,
        urls,
        join(doi),
        join(pm),
        join(bp),
        org,
        orgbase,
        study_class,
        join(dd),
        join(mods),
        join(checks),
        den,
        join(hints),
        g.get("public_date") or a.get("public_date", ""),
        g.get("registered_GSMs", ""),
        join(alt - {acc}),
        len(don[p]) or "",
        len(bios[p]) or "",
    ]
write(
    "study_evidence.tsv",
    "project disease_id disease modality evidence_class evidence_method registry_status n_reported unit_type unit_note n_cases_reported case_cells_reported clinical_evidence review_note study_url source_alias provenance",
    ev,
)
# Evidence levels reflect shared units of data, not equivalence of patients.
pairs = defaultdict(lambda: defaultdict(set))
group_rows = []
seen_context = set()


def add(a, b, why, value):
    if a != b and a in links and b in links:
        pairs[tuple(sorted((a, b)))][why].add(value)


for fid, ids in sorted(files.items()):
    if len(ids) < 2:
        continue
    for a, b in combinations(sorted(ids), 2):
        add(a, b, "same_file_" + manifest[fid]["category"], fid)
for (kind, v), ids in sorted(groups.items()):
    if len(ids) < 2:
        continue
    group_id = hashlib.sha256(f"{kind}\t{v}".encode()).hexdigest()[:18]
    collapse = (
        kind not in ("gsm", "external_id", "encode_donor", "encode_biosample") and len(ids) > 20
    )
    for p in sorted(ids):
        group_rows.append([group_id, p, kind, v, len(ids), "group" if collapse else "pairs"])
        if collapse:
            seen_context.add(p)
    if collapse:
        continue
    for a, b in combinations(sorted(ids), 2):
        add(a, b, kind, v)
for r in read("来源复核/GEO/geo_known_overlap.tsv", z):
    if r["basis"] == "curated_overlap":
        add("GEO/" + r["GSE_A"], "GEO/" + r["GSE_B"], "curated_overlap", r["notes"])


# Pilot regression check for reported overlapping-periodontal series. No sample-level identification.
def matrix(p):
    path = next(
        Path(manifest[f]["path"]) for f in files_byproj[p] if "series_matrix" in manifest[f]["name"]
    )
    with gzip.open(path, "rt") as stream:
        for row in stream:
            if row.startswith("!series_matrix_table_begin"):
                break
        n = len(next(stream).split("\t")) - 1
        mat = {}
        for row in stream:
            if row.startswith("!series_matrix_table_end"):
                break
            label, _, nums = row.partition("\t")
            vec = np.fromstring(nums, sep="\t")
            if len(vec) == n and np.isfinite(vec).all():
                mat[label] = vec
    return mat


def correlate_ma(p1, p2):
    a = matrix(p1)
    b = matrix(p2)
    keep = sorted(set(a) & set(b))

    def centered(m):
        x = np.stack([m[k] for k in keep])
        x -= x.mean(axis=1, keepdims=True)
        x -= x.mean(axis=0, keepdims=True)
        return x / np.linalg.norm(x, axis=0, keepdims=True)

    corr = centered(a).T @ centered(b)
    ii = np.arange(corr.shape[0])
    jj = corr.argmax(axis=1)
    mutual = corr.argmax(axis=0)[jj] == ii
    top = corr[ii, jj]
    counts = [int((mutual & (top > v)).sum()) for v in (0.90, 0.95, 0.99)]
    return [
        p1,
        p2,
        len(keep),
        *corr.shape,
        int(mutual.sum()),
        *counts,
        round(float(np.median(top)), 5),
    ]


oral = correlate_ma("GEO/GSE10334", "GEO/GSE16134")
print("oral", oral)
write(
    "overlap_oral_check.tsv",
    "project_a project_b probes_common samples_a samples_b mutual_nearest mutual_r_gt_090 mutual_r_gt_095 mutual_r_gt_099 median_best_r_a_to_b",
    [oral],
)
add(oral[0], oral[1], "documented_review", "GSE16134 原检索表提示与 GSE10334 检查取材或供者重叠")
if oral[7] > 0:
    add(oral[0], oral[1], "expression_similarity", f"{oral[7]} mutual nearest with r>0.95")
write("overlap_groups.tsv", "group_id project basis value n_projects expansion", group_rows)
overlap = []
direct = {"biosample", "gsm", "encode_donor", "encode_biosample", "same_file_result"}
source = {
    "bioproject",
    "external_id",
    "named_resource",
    "curated_overlap",
    "expression_similarity",
    "documented_review",
}
levels = ["shared_record", "linked_source", "context_only", "no_link"]
prlinks = defaultdict(Counter)
for (a, b), why in sorted(pairs.items()):
    level = levels[0 if direct.intersection(why) else 1 if source.intersection(why) else 2]
    for p in (a, b):
        prlinks[p][level] += 1
    lead = "; ".join(f"{k}={sorted(vals)[0]}" for k, vals in sorted(why.items()))
    dz = {d for d, m in links[a]} & {d for d, m in links[b]}
    overlap.append(
        [
            a,
            b,
            level,
            join(why),
            join(dz),
            len(why.get("gsm", [])),
            len(why.get("same_file_result", [])),
            len(why.get("same_file_annotation", [])),
            lead,
        ]
    )
write(
    "overlap_pairs.tsv",
    "project_a project_b level reasons shared_disease_ids gsm_shared result_files_shared annotation_files_shared evidence_example",
    overlap,
)


def priority(p):
    return next(
        (lv for lv in levels if prlinks[p][lv]), "context_only" if p in seen_context else "no_link"
    )


studies = []
for p, r in sorted(rows.items()):
    studies.append(r + [join(flags[p]), sum(prlinks[p].values()), priority(p)])
write(
    "studies.tsv",
    "project source accession title study_url doi pmid bioproject species species_basis study_class disease_ids modalities case_evidence_status denominator_note treatment_hint public_date geo_registrations aliases encode_donor_n encode_biosample_n review_flags overlap_count dedup_priority",
    studies,
)
print("coverage", Counter(r[10] for r in studies), Counter(r[9] for r in studies))
print(
    "priorities",
    Counter(r[-1] for r in studies),
    Counter(r[2] for r in overlap),
    "groups",
    len(set(r[0] for r in group_rows)),
)
print("flags", Counter(k for v in flags.values() for k in v))
print("reasons", Counter(k for cat in pairs.values() for k in cat))
print(
    "titles",
    sum(bool(r[3]) for r in studies),
    "PMIDs",
    sum(bool(r[6]) for r in studies),
    "DOIs",
    sum(bool(r[5]) for r in studies),
)
print("treatments", sum(bool(r[15]) for r in studies))
print("shared oral", Counter(r[2] for r in overlap if "08.01" in r[4]))
print(
    "ENCODE labels",
    len([p for p in ps if don[p]]),
    len(set.union(*(don[p] for p in ps))),
    len(set.union(*(bios[p] for p in ps))),
)
# Fail loudly if the source or the mapping changed unexpectedly.
assert len(studies) == len(set(r[0] for r in studies)) == len(links)
assert all(r[3] and r[4].startswith("http") for r in studies)
assert len(ev) == len({(r[0], r[1], r[3]) for r in ev})
assert all(not r[7] or r[9] for r in ev)
assert all(a < b and a in links and b in links for a, b, *_ in overlap)
assert all(r[0] in links and r[1] in files_byproj[r[0]] for r in orgreview)
groups_n = Counter(r[-1] for r in studies)
host = Counter((r[2], r[5]) for r in orgreview)
flcounts = Counter(f for p in ps for f in flags[p])
cs = Counter(r[10] for r in studies)


def count(n):
    return sum(bool(r[n]) for r in studies)


text = f"""# HiMOHub 项目和队列重叠核查

## 结论和优先动作

- 共 {len(studies):,} 个来源与编号组合。其中 {cs["patient_associated"]:,} 个关联到病例研究，{cs["genetic_summary"]:,} 个为遗传汇总。覆盖未下齐的计划项目，下载完成状态另查文件清单。临床清单中关联的项目可能含模型、参照、其他病种或非人源材料。发布前必须落实到标本分组。
- 多发性硬化症的 {flcounts["encode_assays"]} 个 ChIP-seq 登记项目同属 PRJNA63443。GEO 标本注释只覆盖 {len(set.union(*(don[p] for p in ps)))} 个不同 ENCODE 供者编号与 {len(set.union(*(bios[p] for p in ps)))} 个 ENCODE 生物样本编号。它们应按供者和细胞群归档，不能将每个项目当作独立的病例队列。
- 牙周炎 GSE10334 和 GSE16134 有 {oral[7]} 对表达特征高度相近的样本。建议在排除复用前放入同一个训练或评估分区，主分析只留一项并轮换做敏感性分析。GSE10334 的健康牙龈位点来自患者，病例内局部对照需与独立健康人群分开。
- 另有三对牙周炎项目在原始检索资料中明确标记重叠。GSE173078 与 GSE173081 的表达和甲基化来自同批标本。GSE174609 与 GSE244515 有部分基线复用。GSE31568 与 GSE61741 的病例标签存在重复。GSE164241 与 HCA 50151324-f3ed-4358-98af-ec352a940a61 是共同来源的例子。跨模态复用可以用于联合分析，在患者映射未核实之前不应加总人数。

## 项目及疾病证据

以 links.tsv 的项目、病种和拆开的检测标签为联合键。公共基因注释不计入研究。关联《下载文件与字节数》中的病例及遗传对象对应表，保留了补录的 E-MTAB-16986。共 {len(ev):,} 条项目、病种和模态证据，已检查一一匹配。证据状态描述 2026-11-30 清单核验工作，不能代替当前的标本审查。

- studies.tsv 按 project 唯一。题名和项目网址优先使用 GEO 项目索引，其他来源回退到登记记录。GWAS 题名通常是表型名称，部分专题资源只有描述文字，{flcounts["sparse_title"]} 个题名过短或等同于登录号。{count(6):,} 个项目有关联 PMID，{count(5):,} 个有 DOI。PMID 来自 GEO 项目页或 GWAS 提交别名，DOI 来自明确的登录号或对应 PMID 的本地文献表。可能有多篇论文，仅能作为追溯信息。尚未逐份检查出版状态。
- study_evidence.tsv 按病种和检测分行。n_reported 配合 unit_note 使用。n_cases_reported 只保留原表提供的病例供者分母，{len({r[0] for r in ev if r[10]})} 个项目至少有一项分母。不能把表中不同病种、组织、重复访视或技术份数合计为独立人数。临床证据字段的 curated 代表原清单明确标记人工核查或独立供者表，registry 代表其余来源的登记或专题证据，summary 表示遗传汇总。
- treatment_hint 从标题、病例证据和 GEO 摘要按药物、干预、疗效、时间与活动度关键词提取，{count(15)} 个项目有至少一个提示。提示可能来自体外药物处理或计划性描述，只有逐列核对施治记录、临床结局和配对主键后才能建立比较。

## 人体范围和排除依据

species_basis 指明物种依据。优先 GEO、ArrayExpress 注册信息，再用可见的 HCA 供者和公开标本表。{sum(r[10] == "patient_associated" and not r[8] for r in studies)} 个病例相关项目和全部遗传汇总没有取得该字段，须另查证据。空值不代表未入组或非人类。

- study_organism_review.tsv 仅列带有非标准人类标签的行。GEO 第一个通道有 {host["geo_samples.tsv.gz", "exclude_human_host"]} 个非人体记录、{host["geo_samples.tsv.gz", "control_only"]} 个空白或合成材料。还要检查双通道参考样本。HCA 供者表和公用标本表中的小鼠记录分别为 {host["hca_donors.tsv", "exclude_human_host"]} 和 {host["public_observations.tsv", "exclude_human_host"]} 行，供者与标本分母不可相加。exclude_human_host 标记不纳入人体宿主表达分析，control_only 保留作技术参照，microbiome_only 只用于微生物研究，check_manually 需人工区分。保留原始记录，尚未物理删除或修改矩阵。
- review_flags 用竖线分隔。混合物种标签 {flcounts["mixed_organism_label"]} 项，肿瘤词 {flcounts["oncology_title"]} 项，模型、培养或刺激相关题名 {flcounts["model_or_stimulation_title"]} 项。以上可重叠，均为逐标本复核线索，不能作为整个项目的排除依据。其余标记涵盖多病种、多技术、GSM 极少、混池、二次利用细胞、登记复用提示等。未触发标记也不代表已通过临床核查。

## 复用线索及比较边界

- overlap_pairs.tsv 列 {len(overlap):,} 对项目。overlap_groups.tsv 为组成员明细，含 {len(set(r[0] for r in group_rows))} 个非单例组。按项目取最强 dedup_priority。共享 GSM、BioSample、ENCODE 编号或同一结果文件的 shared_record 有 {groups_n["shared_record"]} 项。共同项目别名、明确的复用线索、资源系列或高表达相似性的 linked_source 另有 {groups_n["linked_source"]} 项。context_only 有 {groups_n["context_only"]} 项，仅共享论文、集合、较长的规范化标题或注释等。no_link 有 {groups_n["no_link"]} 项，缺乏线索不等于独立。共享文件可能仅为已发布的补充结果，不能据此推断患者相同。
- 采用本地 60 病种证据包内的跨库别名、GEO 与 SRA 映射、GSM 记录和人工重叠备注，结合当前下载的 GEO 样本表。跨项目复用 {sum(k == "gsm" and len(v) > 1 for (k, _), v in groups.items())} 个 GSM，涉及 {sum("gsm" in why for why in pairs.values())} 对 GSE。为减少无意义的两两组合，超过 20 个项目的公共论文或大项目等只列组成员。明确共享的供者、标本、GSM 或外部登记号仍逐对保留。overlap_count 只计有逐对记录的其他项目。未自动合并任何患者，也未给出全库去重患者数。
- overlap_oral_check.tsv 对原表提示可能重叠的两套 GPL570 牙龈芯片进行补充检查。两项目各有 {oral[3]} 和 {oral[4]} 份样本。在 {oral[2]:,} 个共同探针中，先在每个项目内按探针减去其队列均值，再算样本表达向量的跨项目 Pearson 相关。{oral[5]} 对互为最近邻，相关系数分别超过 0.90、0.95、0.99 的有 {oral[6]}、{oral[7]}、{oral[8]} 对。这一统计核查只覆盖该指定项目对，受生物相似性、批次和预处理影响。不能用于认定同一个体或精确扣减重复患者。
"""
(ROOT / "report" / "study_notes.md").write_text(text, encoding="utf8")
print("Project linkage checks passed.")
