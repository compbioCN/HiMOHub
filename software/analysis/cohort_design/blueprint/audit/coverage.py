"""Usage audit. Counts registration, modeled assays, analysis inclusion and readiness separately."""

from pathlib import Path
import sqlite3, sys, json, csv
from collections import Counter
import pandas as pd

out = Path(__file__).resolve().parent
root = out.parents[2]


def read(stem):
    return pd.read_csv(
        root / (stem + ".tsv"), sep="\t", dtype=str, keep_default_na=False
    )


def save(d, stem):
    d.to_csv(out / (stem + ".tsv"), index=False, sep="\t", float_format="%.0f")


def keyed(d):
    assert d.project.is_unique
    return d.set_index("project")


def join(v):
    return " / ".join(sorted(set(map(str, v))))


def join_model(v):
    return ", ".join(f"{k} ×{n}" for k, n in sorted(Counter(v).items()))


def grouped_n(x, start, end):
    return x.groupby(start)[end].nunique()


def group(d, cols):
    return d.groupby(cols, sort=False)


routes = pd.read_csv(out / "route.tsv", sep="\t", keep_default_na=False).set_index("原始标签")
labels = list(routes.index)
m = read("source_registry/tables/project_modalities")
d = read("source_registry/tables/diseases")
q = keyed(read("source_registry/tables/project_qc"))
assert set(labels) == set(m.modality) and len(q) == m.project.nunique() == 3142
assert len(d) == 60
p = sqlite3.connect(
    (root / "study_harmonization/HiMOHub_atlas.sqlite").as_uri() + "?mode=ro", uri=True
)
p3 = pd.read_sql(
    """SELECT category AS batch,id,contrast,project,modality,disease_id,tissue,unit,n1,n0
 FROM comparison WHERE category!='fine' AND modality NOT IN ('DNA_methylation','CpG_RNA')""",
    p,
)
p.close()
p3["model"] = "P" + p3.id.astype(str)
s = read("assay_comparisons/report/models")
s = s[s.role.isin(["supplement", "expanded_panel"])].copy()
s["model"] = "S" + s.id
models = pd.concat([p3, s[p3.columns]], ignore_index=True)
models["任务"] = models.modality.map(
    {code: r["任务"] for _, r in routes.iterrows() for code in r["已建模类型"].split(",") if code}
    | {"microbiome_KO": "X09"}
)
assert models["任务"].notna().all()
assert models.model.is_unique
# The replacement snRNA design counts once under the original project, with updated sample counts.
replacement = read("assay_comparisons/report/models").query("role=='replacement'").iloc[0]
k = (models.project == replacement.project) & (models.modality == "snRNA")
assert k.sum() == 1
for a in ["model", "contrast", "n1", "n0", "unit"]:
    models.loc[k, a] = "S" + replacement.id if a == "model" else replacement[a]
models = models.join(q.modalities.rename("登记技术"), on="project")
models["登记技术"] = models["登记技术"].fillna("原登记外补入")
models["disease"] = models.disease_id.map(d.set_index("disease_id").disease)
assert not models.disease.isna().any()
save(
    models[
        [
            "model",
            "project",
            "disease_id",
            "disease",
            "tissue",
            "modality",
            "contrast",
            "unit",
            "n1",
            "n0",
            "任务",
            "登记技术",
        ]
    ],
    "historical_models",
)
# The bulk-only registry is fixed before the additions and platform reassignment.
b = keyed(read("study_harmonization/bulk/registry"))
r = keyed(read("assay_comparisons/bulk/registry"))
b.loc[r.index, ["status", "reason", "n_contrasts"]] = r[["status", "reason", "n_contrasts"]]
bulk = models[models.modality.isin(["array", "bulk_RNA"])].copy()
assert len(bulk) == 677 and bulk.project.nunique() == 475 and bulk.disease_id.nunique() == 51
assert set(b.query('n_contrasts!="0"').index) == set(bulk.project) & set(b.index)
assert len(b) == 1131 and len(b.query('n_contrasts=="0"')) == 663
a = read("bulk_contrasts/atlas/contrasts").merge(
    read("program_transfer/reference/bulk_models")[["idx", "project", "reference_label", "reference_class"]],
    on=["idx", "project"],
    validate="1:1",
)
t = read("cohort_inventory/therapy/models").query(
    "role in ['active','placebo'] and modality in ['array','bulk_RNA']"
)
assert len(t) == 61
keys = ["project", "contrast"]
a["primary"] = (a.design == "case_ref") & (a.compartment != "unpooled")
a["strict"] = (
    a.primary
    & (a.reference_class == "explicit_healthy")
    & (a[["n1", "n0"]].astype(int).min(axis=1) >= 5)
)
a["platform_type"] = a.assay.map(lambda u: "芯片" if u == "array" else "测序")
a["material"] = a.disease_id + " " + a.compartment
c = a[a.primary].copy()
assert (len(c), c.block.nunique(), c.project.nunique(), c.disease_id.nunique()) == (
    274,
    215,
    226,
    37,
)
z = bulk.merge(
    a[
        keys
        + ["idx", "block", "assay", "compartment", "reference_label", "design", "primary", "strict"]
    ],
    how="left",
    on=keys,
    validate="1:1",
).merge(t[keys + ["role"]], how="left", on=keys, validate="1:1")
assert z.idx.notna().sum() == 654 and z.role.notna().sum() == 61
z["复核入口"] = z.project.map(
    lambda v: "常规登记" if v in b.index else ("由空间改派" if v in q.index else "后补")
)
z["旧组织合并候选"] = z.primary.map({True: "是", False: "否"}).fillna("未进 bulk comparison 子集")
z["明示健康且每臂至少5单位"] = z.strict.map({True: "是", False: "否"}).fillna("未分级")
z["用途"] = z.apply(
    lambda x: "随访独立检验"
    if pd.notna(x.role)
    else (
        "复核材料及对照"
        if pd.isna(x.idx)
        else {
            "case_ref": "核对病例参照",
            "local": "局部比较",
            "other": "核对干预或其他设计",
            "secondary": "辅助比较",
        }[x.design]
    ),
    axis=1,
)
save(
    z[
        [
            "model",
            "project",
            "disease",
            "tissue",
            "modality",
            "contrast",
            "unit",
            "n1",
            "n0",
            "复核入口",
            "idx",
            "block",
            "compartment",
            "reference_label",
            "旧组织合并候选",
            "明示健康且每臂至少5单位",
            "role",
            "用途",
        ]
    ],
    "bulk",
)
sys.path.insert(0, str(root / "reference_atlas/release"))
from open_atlas import summary

db = summary()
sc = keyed(pd.read_sql("SELECT * FROM analysis_projects", db))
counts = keyed(
    pd.read_sql(
        """SELECT s.project,
 SUM(CASE WHEN s.donor!='' THEN s.n ELSE 0 END) AS has_donor,
 SUM(CASE WHEN s.donor!='' AND u.scale='counts' THEN s.n ELSE 0 END) AS has_both
 FROM analysis_strata AS s JOIN unit AS u USING(unit) GROUP BY s.project""",
        db,
    )
)
db.close()
sc = sc.join(counts)
assert (len(sc), sc.profiles.sum(), sc.has_both.sum()) == (260, 23031807, 15742936)
sc["缺供者"] = sc.profiles - sc.has_donor
reg = keyed(read("reference_atlas/release/projects"))
sc = reg[["status", "block", "canonical", "reason"]].join(sc)
ls = []
for key in ["lineage", "cluster"]:
    u = read("cohort_design/screen_" + key)
    u = u[u.min_arm.astype(int) >= 5].copy()
    ls.append(u)
    sc[key] = u.groupby("project").size().reindex(sc.index, fill_value=0)
assert [len(x) for x in ls] == [135, 332]
save(sc.reset_index(), "sc")
sdis = set(pd.concat(ls).diagnosis_code)
assert len(sdis) == 16
d["大类候选"] = d.disease_id.map(ls[0].groupby("diagnosis_code").size())
d["亚群候选"] = d.disease_id.map(ls[1].groupby("diagnosis_code").size())
for tag, fr in [
    ("测序", bulk[bulk.modality == "bulk_RNA"]),
    ("芯片", bulk[bulk.modality == "array"]),
    ("旧组织合并", c),
    ("明示健康≥5", c[c.strict]),
]:
    d[tag + "比较"] = d.disease_id.map(fr.groupby("disease_id").size())
    d[tag + "项目"] = d.disease_id.map(grouped_n(fr, "disease_id", "project"))
d["旧组织合并来源组"] = d.disease_id.map(grouped_n(c, "disease_id", "block"))
d.iloc[:, 3:] = d.iloc[:, 3:].fillna(0).astype(int)


def route(x):
    if x.disease_id in sdis:
        return "细胞初筛及组织合并均有" if x["旧组织合并比较"] else "仅有细胞初筛"
    return "组织层补充" if x["旧组织合并比较"] else "另查其他设计"


d["两类筛选"] = d.apply(route, axis=1)
save(d, "diseases")


def measures(df):
    return [
        len(df),
        df.project.nunique(),
        df.block.nunique(),
        df.platform_type.nunique(),
        len(df[df.assay == "array"]),
        len(df[df.assay != "array"]),
    ]


outrows = []
for (dis, mat), u in c.groupby(["disease_id", "compartment"]):
    g = u[u.strict]
    outrows.append(
        [dis, u.iloc[0].disease, mat, "有" if dis in sdis else "无"]
        + measures(u)
        + measures(g)
        + [join(u.project)]
    )
contexts = pd.DataFrame(
    outrows,
    columns=["编号", "疾病", "材料", "细胞初筛"]
    + [
        prefix + t
        for prefix in ["", "严格"]
        for t in ["比较", "项目", "来源组", "平台类", "芯片比较", "测序比较"]
    ]
    + ["项目编号"],
)
save(contexts.sort_values(["细胞初筛", "来源组"], ascending=[True, False]), "contexts")
e = c[~c.disease_id.isin(sdis)]
for j in [e, e[e.strict]]:
    co = j.groupby(["disease_id", "compartment"])
    print(
        "bulk complement:",
        j.disease_id.nunique(),
        measures(j),
        co.ngroups,
        (co.block.nunique() >= 2).sum(),
        (co.platform_type.nunique() == 2).sum(),
    )
assert (len(e), e.project.nunique(), e.block.nunique(), e.disease_id.nunique()) == (
    144,
    129,
    122,
    24,
)
# Record one line per original project x label. A different technology in the same project does not count.
g = keyed(read("study_harmonization/genetics/trait").assign(project=lambda x: "GWAS Catalog/" + x.project))
mi = read("study_harmonization/multi/inventory").set_index(["project", "modality"])
ext = keyed(read("assay_comparisons/extended/registry"))
meth = keyed(read("assay_comparisons/methyl/registry"))
extra = read("assay_comparisons/more_methyl/registry")
extra = extra.groupby("project").agg({"status": join, "decision": join})
extra.index = "GEO/" + extra.index
allhits = models.groupby("project").modality.agg(join_model)
dname = d.set_index("disease_id").disease
new = set(labels[3:6] + [labels[17]])
summaries = []
records = []
for label, rte in routes.iterrows():
    source = m[m.modality == label]
    groupids = set(source.project)
    matched = models[models.modality.isin(rte["已建模类型"].split(","))]
    active = matched.groupby("project").size()
    summaries.append(
        [
            label,
            len(groupids),
            q.loc[list(groupids)].block_id.nunique(),
            source.disease_id.nunique(),
            len(groupids & set(active.index)),
            len(active),
            len(matched),
            rte["任务"],
            rte["主要去向"],
            rte["用途与边界"],
        ]
    )
    for pr, fr in source.groupby("project"):
        state = "待核对"
        reason = ""
        row = q.loc[pr]
        if (pr, label) in mi.index:
            old = mi.loc[(pr, label), :]
            state = "早期记录 " + old.status
            reason = old.reason
        if label == labels[15] and pr in meth.index:
            state, reason = meth.loc[pr, ["status", "reason"]]
            if pr in extra.index:
                state, reason = extra.loc[pr, ["status", "decision"]]
        if label in [labels[i] for i in (14, 16, 23, 24)] and pr in ext.index:
            state, reason = ext.loc[pr, ["status", "reason"]]
        if state == "早期记录 modeled_now" and label == labels[6]:
            state = "合并至唇腺空间研究"
            reason = "11 份登记由同一个主编号汇总，不能按 11 个独立队列计算。"
        if state == "早期记录 modeled_now" and label == labels[21]:
            state = "按脂质组分析"
        if label == labels[0]:
            state = "已入命名图谱" if pd.notna(sc.loc[pr, "profiles"]) else sc.loc[pr, "status"]
            reason = sc.loc[pr, "reason"]
        elif label in labels[1:3]:
            state = b.loc[pr, "status"]
            reason = b.loc[pr, "reason"]
        elif label in new:
            state = "新增独立任务"
            reason = "尚无专属模型。先核对样本、平台、背景与技术重复。"
            if "Mint-ChIP" in row.title:
                reason = "147 项集中在同一来源组，先核对供者和抗体，仅有病例的材料作调控参考。"
            if pr == "GEO/GSE89081":
                reason = "小 RNA 与靶向表达双标签，按实测靶标去重。"
        elif label == labels[18]:
            state = "有候选窗口" if int(g.loc[pr, "windows"]) else "无可用窗口"
            reason = "已按原候选表扫描，不等同于全基因组富集。"
        elif label in labels[19:21]:
            state = "作者汇总已索引"
            reason = "完整逐变异数据需另核。"
        if pr in active.index and label != labels[0]:
            state = "已有历史比较"
            reason = "按实际模型类型统计。新图谱相关检验待复核。"
        if pr == "GEO/GSE127773":
            state = "平台改派至芯片"
            reason = "原归入测序，既有模型为 GPL21185 芯片。另核体外处理。"
        if pr == "GEO/GSE228953":
            state = "已改派至 bulk RNA"
            reason = "原空间登记，按滑膜组织 RNA 建模。"
        if label == labels[7] and "hold" in state:
            reason += " 已有 IF 比较来自其他登记。"
        if label == labels[11] and pr == "GEO/GSE345981":
            state = "同条码初筛"
            reason = "60,213 条联测记录。样本内复核，病例和批次重合。"
        if not reason and state == "待核对":
            reason = "未在同类历史模型中命中。按原始矩阵、样本和补充清单继续核对。"
        tasks = rte["任务"]
        if pr == "GEO/GSE228953":
            tasks = "X10,X11,W08,W17"
        if pr == "GEO/GSE127773":
            tasks = "X10,X11,W17"
        if pr == "GEO/GSE89081":
            tasks = "X12,X14"
        if label == labels[21] and state == "按脂质组分析":
            tasks = "X08"
        if label == labels[5] and "mir" in row.title.lower().replace("-", ""):
            tasks = "X12,X14"
            if pr != "GEO/GSE89081":
                reason = "题名提示 miRNA，按实际靶标与 X12 联合复核。"
        records.append(
            [
                pr,
                label,
                join(fr.disease_id),
                join(fr.disease_id.map(dname)),
                tasks,
                state,
                int(active.get(pr, 0)),
                allhits.get(pr, ""),
                reason,
                row.block_id,
                row.title,
                row.study_url,
            ]
        )
summarydf = pd.DataFrame(
    summaries,
    columns=[
        "登记技术",
        "登记项目",
        "一期来源组",
        "登记病种",
        "原标签同类命中项目",
        "按实际技术的项目",
        "历史比较",
        "任务",
        "图号",
        "分析范围",
    ],
)
save(summarydf, "summary")
regdf = pd.DataFrame(
    records,
    columns=[
        "项目编号",
        "原登记技术",
        "疾病编号",
        "疾病",
        "任务",
        "使用记录",
        "同类历史比较",
        "项目下各技术历史比较",
        "说明或待核问题",
        "一期来源组",
        "研究标题",
        "来源",
    ],
)
save(regdf, "projects")
n = regdf[regdf["原登记技术"].isin(new)]
assert (len(regdf), len(n), n["项目编号"].nunique(), n["同类历史比较"].sum()) == (3151, 347, 346, 0)
assert not set(n["项目编号"]) & set(models.project)
assert int((g.windows.astype(int) > 0).sum()) == 947
assert len(e[e.strict]) == 48 and e[e.strict].disease_id.nunique() == 15
prior = contexts[contexts["细胞初筛"] == "无"]
assert (
    len(prior),
    sum(prior["来源组"] >= 2),
    sum(prior["平台类"] == 2),
    sum(prior["严格平台类"] == 2),
) == (52, 28, 16, 4)
assert (len(sc), int(sc.profiles.sum()), int(sc.has_donor.sum()), int(sc["缺供者"].sum())) == (
    379,
    23031807,
    15801573,
    7230234,
)
assert len(models) == summarydf["历史比较"].sum() + 1  # one new metagenome KO model
print(summarydf.iloc[:, :7].to_string(index=False), len(models))
print(d["两类筛选"].value_counts().to_dict())
