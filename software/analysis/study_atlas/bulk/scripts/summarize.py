from common import *
import json, sys, io
from scipy.stats import false_discovery_control
from collections import Counter, defaultdict

jobs = read("design.tsv")
assert len(jobs) == len({x["contrast"] for x in jobs})
panel = set(cols("select symbol from panel"))
hits = set(cols("select symbol from discovery where iut_bh<0.05"))
assert len(panel) == 101 and len(hits) == 5
staged = {x["project"]: x for x in read("staged.tsv")}
for j in jobs:
    (r,) = read("work/" + j["contrast"] + ".info.tsv")
    assert all(r[k] == j[k] for k in j)
    j.update(r)
    j["n1"] = int(j["n1"])
    j["n0"] = int(j["n0"])
    j["n_test"] = int(j["n_test"])
    j["disease"] = cols("select disease from main.diseases where disease_id=?", j["disease_id"])[0]
    j["filename"] = staged[j["project"]]["filename"]
    j["sha256"] = staged[j["project"]]["sha256"]
group = sorted(set(x["project"] for x in jobs))
assert set(group).isdisjoint(cols("select project from analyses"))
available = [x for x in jobs if x["score"]]
for j, fdr in zip(available, false_discovery_control(np.array([r["p"] for r in available], float))):
    j["q"] = fdr
write("contrasts.tsv", jobs)
by = defaultdict(list)
for x in jobs:
    by[x["project"]].append(x)
initial = {p: n for p, n in c.execute("select project,count(*) from v_scores group by project")}
queue = defaultdict(list)
for r in q("select * from contrast_queue"):
    queue[r["project"]].append(r)
other = {
    "GEO/GSE12021": (
        "shared_source",
        "滑膜样本标题和标本编号与 GSE55457 高度相似，不能计为独立复现",
    ),
    "GEO/GSE147878": ("shared_source", "临床标签及芯片号与 GSE143303 气道研究存在复用风险"),
    "GEO/GSE125818": ("review_scale", "背景校正后有负值且跨度大，待核实变换"),
    "GEO/GSE129934": ("species_review", "小鼠特征 ID 与人类登记不一致"),
    "GEO/GSE182797": ("pooling_review", "RNA 混池与供者关系需核对"),
    "GEO/GSE132006": ("targeted_review", "靶向 RCC，按面板处理并核对同人全血与 PBMC"),
}
issues = [
    ("mouse_feature_ids", "species_review", "小鼠参考标识"),
    ("targeted_files", "targeted_review", "靶向面板"),
    ("variant_files", "assay_review", "基因分型"),
    ("single_cell_title", "assay_review", "疑似单细胞"),
    ("animal_title", "species_review", "核对实验物种"),
    ("check_RNA_class", "assay_review", "确认 RNA 分子类别"),
    ("oncology_title", "population_review", "核对肿瘤背景"),
    ("model_or_perturbation_title", "population_review", "核对实验模型与刺激处理"),
    ("verify_population", "population_review", "需逐样本确认研究人群"),
    ("overlap_block", "shared_source", "需排查来源重叠"),
    ("multiple_platforms", "platform_review", "拆分多平台样本"),
    ("review_samples", "sample_review", "分组和实验材料待复核"),
]
why = {
    "manual_format_or_summary": "核对文件结构，未定位常规矩阵",
    "matrix_labels_unverified": "矩阵列标签仍需映射",
    "multi_matrix_all_ids": "多矩阵才覆盖全部标签，待拆分组织和批次",
    "partial_matrix_ids": "仅定位部分矩阵列",
    "partial_sample_files": "仅覆盖部分单样本文件",
    "per_sample_ids": "待逐标本统一基因表和定量尺度",
}


def triage(r):
    p = r["project"]
    alerts = (r["risk_flags"] or "").split("|")
    if p in initial:
        return "discovery_cohort_modeled", "第二阶段已纳入所选比较"
    if p in by:
        return "study_atlas_modeled", "第三阶段已纳入所选比较，仍有未使用样本或分组时以设计为准"
    if p in other:
        return other[p]
    for key, code, desc in issues:
        if key in alerts:
            return code, desc
    if r["alignment"] in why:
        return "resolve_matrix", why[r["alignment"]]
    if not queue[p]:
        return "design_review", "未命中初筛病例与健康标签比较，另查配对、时间、亚型等设计"
    if "no_GEO_donor_codes" in alerts:
        return "sample_review", "候选比较待核对重复标本、供者与临床分组"
    return "platform_review", "候选比较需核实平台、处理尺度和临床分组"


registry = []
for r in q("select * from bulk_projects order by project"):
    p = r["project"]
    state, reason = triage(r)
    block = by[p][0]["block_id"] if p in by else r["block_id"]
    if p == "GEO/GSE12021":
        block = "RA_24690414"
    if p == "GEO/GSE147878":
        block = "Airway_Newcastle"
    registry.append(
        dict(
            project=p,
            modality=r["modality"],
            disease_ids=r["disease_ids"],
            status=state,
            reason=reason,
            n_contrasts=initial.get(p, len(by[p])),
            n_leads=len(queue[p]),
            n_files=r["n_files"],
            alignment=r["alignment"],
            block_id=block,
            platforms=r["platforms"],
            sample_risks=r["risk_flags"],
            source_registry_flags=r["source_registry_flags"],
        )
    )
assert len(registry) == 1131
write("registry.tsv", registry)
print("registry", Counter(x["status"] for x in registry), flush=True)
members = read("work/samples.tsv")
write(
    "membership.tsv", [{k: x[k] for k in ["contrast", "sample_id", "arm", "col"]} for x in members]
)
evidence = []
total = 0
with (
    open("evidence.tsv.gz", "wb") as raw,
    gzip.GzipFile(filename="", fileobj=raw, mode="wb", compresslevel=3, mtime=0) as out,
):
    for j in jobs:
        with gzip.open("work/" + j["contrast"] + ".de.tsv.gz", "rb") as f:
            head = next(f)
            if not total:
                out.write(head)
                first = head
            assert head == first
            b = f.read()
            out.write(b)
            x = b.decode().splitlines()
            assert len(x) == j["n_test"]
            total += len(x)
            rows = [r.split("\t") for r in x]
            names = [r[2] for r in rows if r[2]]
            assert len(names) == len(set(names)) == int(j["n_mapped"])
            assert len(set(r[1] for r in rows)) == len(rows)
            assert {r[0] for r in rows} == {j["contrast"]}
            arr = np.asarray([r[3:] for r in rows], float)
            assert (
                np.isfinite(arr).all()
                and (arr[:, 2] <= arr[:, 0]).all()
                and (arr[:, 0] <= arr[:, 3]).all()
            )
            assert np.max(abs(false_discovery_control(arr[:, 4]) - arr[:, 5])) < 1e-10
            assert len(set(names) & panel) == int(j["n_panel"])
            assert np.sum((arr[:, 5] < 0.05) & (arr[:, 0] > 0)) == int(j["n_up"]) and np.sum(
                (arr[:, 5] < 0.05) & (arr[:, 0] < 0)
            ) == int(j["n_down"])
            for row in rows:
                if row[2] in hits | panel:
                    evidence.append(dict(zip(head.decode().strip().split("\t"), row)))
write("markers.tsv", evidence)
discovery_cohort_samples = {r["sample_id"] for r in read(p2 / "design/samples.tsv")}
assert not discovery_cohort_samples & {r["sample_id"] for r in members}
stats = dict(
    projects=len(group),
    array_projects=len(set(j["project"] for j in jobs if j["assay"] == "array")),
    diseases=len(set(j["disease_id"] for j in jobs)),
    n_tests=total,
    contrasts=len(jobs),
    score_available=len(available),
    distinct_GSM=len(set(x["sample_id"] for x in members)),
    column_uses=len(members),
    same_GSM_as_discovery_cohort=0,
    projects_with_any_modeled=len(group) + len(initial),
    registry_counts=Counter(x["status"] for x in registry),
    tested_features_sha256=digest("evidence.tsv.gz"),
)
print(stats)
Path("logs/checks.json").write_text(json.dumps(stats, indent=2) + "\n")
