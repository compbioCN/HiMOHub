from audit import *

by = defaultdict(list)
jobs = read("summary.tsv")
for j in jobs:
    by[j["project"]].append(j)
reg = audit(by, jobs, {x["project"]: x for x in read("staged.tsv")})
stats = json.loads(Path("logs/checks.json").read_text())
stats["registry_counts"] = Counter(x["status"] for x in reg)
meta = read("external.tsv")
extra = {
    "GEO/GSE156669": "送交甲基化模型单独处理",
    "GEO/GSE64216": "健康黏膜仅 2 份，每个 OSF 亚组各 2 份",
    "GEO/GSE125866": "仅 2 个正常样本，其余为 OSF 或 OSCC",
    "GEO/GSE274202": "2 例 OSF 背景下的肿瘤与相邻组织，非独立 OSF 病例",
    "GEO/GSE20966": "GPL1352 未纳入本次冻结探针表",
}
for r in meta:
    p = r["project"]
    r.update(
        status="assay_comparisons_modeled" if p in by else "not_in_bulk",
        reason="已通过本轮建模" if p in by else extra[p],
        n_contrasts=len(by[p]),
    )
write("external.tsv", meta)
stats.update(
    external_bulk=sum(int(r["n_contrasts"]) > 0 for r in meta),
    transcriptome_counts=Counter(r["assay"] for r in jobs),
    stage_counts=Counter(x["stage"] for x in reg),
)
Path("logs/checks.json").write_text(json.dumps(stats, indent=2) + "\n")
print(stats)
