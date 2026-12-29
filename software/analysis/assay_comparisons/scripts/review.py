from base import *
from collections import defaultdict, Counter

c = db(Path("assay_comparisons.sqlite"))
before = db(F / "HiMOHub_atlas.sqlite")
both = list(rows("report/models.tsv"))
old = list(rows(F / "inventory/disease.tsv"))
byid = {r["disease_id"]: r for r in old}
assert {r["disease_id"] for r in both} <= set(byid)
main = [r for r in both if r["role"] == "supplement"]
anchor = {
    "02.08": ("VDJ_165045_CP", "胰腺免疫细胞 TCR，对照人数少，不能解释为转录变化。"),
    "04.02": ("PMC7275086__AQP4", "AQP4 阳性，排除 MOG 阳性。面板结论依赖质控。"),
    "05.03": ("GSE25724__contrast", "人胰岛表达芯片，标本级。"),
    "05.04": ("GSE25401__contrast", "皮下脂肪，标本级。"),
    "07.03": ("GSE294965_GBM_vs_Cntrl_All", "靶向肾组织空间面板。对照为肿瘤切除标本未受累部分。"),
    "08.07": ("GSE156669_GPL13534", "颊黏膜 DNA 甲基化，样本小，技术混杂未排除。"),
    "08.08": ("PMC8418087__KO", "确诊慢性红斑型，均女性。功能特征均未通过 BH。"),
    "08.10": ("GSE237398__contrast", "有症状与无症状间比较。其他病灶与健康牙髓的解剖差异另列。"),
    "09.02": ("MAS_4", "原论文图 6C 患者组观测值，不能核对跨图患者或治疗史。"),
}
data = []
adds = []
for dx, r in byid.items():
    a = [v for v in main if v["disease_id"] == dx]
    mode = "prior" if int(r["comparisons"]) else ("supplement" if a else "pending")
    if mode == "supplement":
        k, note = anchor[dx]
        v = next((x for x in a if x["contrast"] == k), None)
        if v == None:
            v = next(x for x in a if x["contrast"].startswith(k.split("_")[0]))
        adds.append(
            dict(
                disease_id=dx,
                disease=r["disease"],
                project=v["project"],
                contrast=v["contrast"],
                modality=v["modality"],
                comparison=v["comparison"],
                unit=v["unit"],
                n1=v["n1"],
                n0=v["n0"],
                tested=v["tests"],
                q05=v["significant"],
                comments=note,
            )
        )
    data.append(
        dict(
            disease_id=dx,
            system=r["system"],
            disease=r["disease"],
            prior_projects=r["projects"],
            prior_comparisons=r["comparisons"],
            status=mode,
            additional_projects=len(set(z["project"] for z in a)),
            additional_comparisons=len(a),
            additional_modalities="|".join(sorted(set(z["modality"] for z in a))),
        )
    )
assert len(adds) == 9 and len(data) == 60
write("report/diseases.tsv", data)
write("report/coverage.tsv", adds)


def groups(items, cols):
    group = defaultdict(list)
    for r in items:
        group[tuple(r[k] for k in cols)].append(r)
    for key, v in sorted(group.items()):
        yield dict(
            dict(zip(cols, key)),
            projects=len(set(z["project"] for z in v)),
            diseases=len(set(z["disease_id"] for z in v)),
            comparisons=len(v),
            tests=sum(int(z["tests"]) for z in v),
            q05=sum(int(z["significant"]) for z in v),
        )


write("report/by_assay.tsv", groups(both, ["modality", "role"]))
write("report/by_role.tsv", groups(both, ["role"]))
write("report/by_stage.tsv", groups(both, ["batch", "role"]))
write(
    "report/bulk_status.tsv",
    (
        dict(status=k, total=n)
        for k, n in Counter(r["status"] for r in rows("bulk/registry.tsv")).most_common()
    ),
)
im = defaultdict(list)
for r in both:
    im[r["project"]].append(r)
mp = defaultdict(list)
for r in rows("more_methyl/registry.tsv"):
    mp["GEO/" + r["project"] if r["project"].startswith("GSE") else r["project"]].append(r)
inventory = []
for t in rows(T / "project_qc.tsv"):
    if "甲基化" not in t["modalities"]:
        continue
    k = t["project"]
    a = [r for r in im[k] if r["modality"] == "DNA_methylation"]
    reg = mp[k]
    inventory.append(
        dict(
            project=k,
            diseases=t["disease_ids"],
            n_files=t["files"],
            status="modeled" if a else "matrix_review" if reg else "inventory_only",
            models=len(a),
            reason="|".join(s["decision"] for s in reg)
            or (
                "see design"
                if a
                else t["review_flags"]
                or "No qualifying group-to-column map confirmed for this release"
            ),
            title=t["title"],
        )
    )
write("methyl/registry.tsv", inventory)
y = []
for r in rows(F / "multi/inventory.tsv"):
    m = r["modality"]
    k = r["project"]
    if not any(w in m for w in ("蛋白", "流式", "CyTOF", "CITE")) or any(
        w in m for w in ("空间", "病理")
    ):
        continue
    a = [s for s in im[k] if s["batch"].startswith("protein")]
    y.append(
        dict(
            project=k,
            modality=m,
            diseases=r["disease_ids"],
            previous=r["status"],
            now="technical_only"
            if a and all(t["role"] == "technical" for t in a)
            else "new_model"
            if a
            else r["status"],
            models=len(a),
            previous_reason=r["reason"],
            scope=" / ".join(sorted(set(s["notes"] for s in a))),
            url=r["url"],
        )
    )
write("protein/registry.tsv", y)
oldproj = set(a[0] for a in before.execute("select distinct project from comparison"))
mproj = {r["project"] for r in main}
bulk = {r["project"] for r in main if r["batch"] == "bulk" or r["contrast"] == "PMC7275086__AQP4"}
oldbulk = set(
    r[0]
    for r in before.execute(
        "select distinct project from comparison where modality in ('array','bulk_RNA')"
    )
)
print(len(oldproj), len(mproj), len(oldproj | mproj), len(bulk), len(oldbulk | bulk), len(oldbulk))
assert len(byid) == 60
print(Counter(r["status"] for r in inventory))
print(Counter(r["now"] for r in y))
