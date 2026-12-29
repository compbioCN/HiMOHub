from common import *
import scipy.stats as stats
from collections import Counter, defaultdict

a = read("summary.tsv")
qa = read("file_audit.tsv.gz")
assert len(qa) == sum(map(len, files.values())) and all(x["check"] == "ok" for x in qa)
assert all(float(r["max_error"]) < 1e-7 for r in read("qa_lm.tsv"))
assert len(read("xenium_qc.tsv")) == 181 and len(read("spots_qc.tsv")) == 66
assert all(int(r["n1"]) >= 3 and (int(r["n0"]) >= 3 or r["unit"] == "subject_pair") for r in a)
assert len(read("if_fov.tsv.gz")) == sum(int(r["fovs"]) for r in read("if_specimen.tsv"))
assert (
    len(read("renal_units.tsv")) == 63
    and sum(int(r["biopsies"]) for r in read("renal_units.tsv")) == 154
)
assert all(int(r["RTS_rows"]) > 0 for r in read("dcc_qc.tsv"))
sourceids = {x["file_id"] for x in read("sources.tsv")}
for f in ["units.tsv", "if_specimen.tsv", "spots_qc.tsv", "dsp_roi.tsv"]:
    assert all(z["file_id"] in sourceids for z in read(f))
seen = defaultdict(list)
with gzip.open("evidence.tsv.gz", "rt") as f:
    rd = csv.DictReader(f, delimiter="\t")
    assert rd.fieldnames == fields.split()
    for r in rd:
        assert r["file_id"] in sourceids and dx[r["disease_id"]] == r["disease"]
        seen[r["contrast"]].append([float(r["p"]), float(r["fdr"])])
for r in a:
    x = np.array(seen[r["contrast"]])
    assert len(x) == int(r["n_tests"]) and sum(x[:, 1] < 0.05) == int(r["n_BH05"])
    np.testing.assert_allclose(stats.false_discovery_control(x[:, 0]), x[:, 1], rtol=1e-10)
print("QA PASS", len(seen), sum(map(len, seen.values())), flush=True)
notes = {
    "E-MTAB-14058": "内膜活检。四个压缩包未建立组织与确诊分组的可靠映射。",
    "E-MTAB-17162": "三个 GEF 样本，不足以支持两组供者模型。",
    "E-MTAB-17297": "四个 Space Ranger 档案已索引，不能满足两组各三名。",
    "GSE183853": "肠黏膜 ROI 归属及同一供者重复关系未确定。",
    "GSE210037": "治疗相关皮炎与本项目银屑病定义不等同，暂不合并。",
    "GSE276193": "混合计数矩阵，未确定可配对的空间坐标和供者。",
    "GSE316643": "标本严重度及分区重复，未证实各级独立患者数。",
    "GSE331382": "GEO overall_design 说明为 bulk RNA-seq 皮损活检，转 bulk 审核。",
    "GSE333244": "4 张切片及合并对象，复用风险且对照不足，仅核文件。",
    "GSE334014": "184 个矩阵列与 GEO 标题编码未建立一对一供者映射，禁止按顺序拼接。",
    "GSE292993": "GSE237120 载玻片编号存在交叉，不作独立队列。已作 DCC 技术汇总。",
    "GSE255312": "Q3 结果和 DCC 同源。染色区域与患者编号尚未验证，未按 ROI 检验。",
    "GSE182825": "两种疾病状态分别对应单张玻片，不以 ROI 作重复。",
    "GSE294965": "63 患者样本，151 个活检标识，3 个跨样本复用，按患者样本归并。外加切片未重复加入。按区域及细胞类分开建模。",
    "GSE234713": "结肠免疫荧光。与前轮同源的转录组，不增加独立人群。",
    "GSE283625": "结肠术后储袋结局分组，转录与荧光共享同一批患者。",
    "GSE314158": "银屑病患者内皮损与非皮损免疫荧光配对，排除参考组织与无映射视野。",
    "GSE347958": "重复 TMA 编号及跨面板复测，部分转录总数与作者元数据不符，仅描述。",
    "GSE283945": "36 个压缩包中 35 个有高分辨率图与点坐标。描述局部灰度和边缘，不推断病理分级。",
    "GSE249729": "切片点位邻接统计。仅部分标本，缺乏分组重复。未见可用独立原始像素文件。",
    "GSE277441": "动脉荧光，每级严重程度仅一份标本。",
    "GSE277435": "疾病状态与组织病理混杂，统计每张片的局部自相关，未合并病变类型。",
    "GSE326094": "单个切片归档，已核目录。",
    "GSE297924": "已核矩阵归档目录，切片及组别不足。",
    "GSE310162": "按标题前缀合并重复编号，限标本簇级推断。",
    "GSE311745": "同一诊断和编号的肾小球合并，编号为推断标本簇。",
    "GSE235714": "同一编号的同标记分区取平均，组别同时伴取材位置差异。",
}
tabs = {
    f: Counter(r["project"] for r in read(f + ".tsv"))
    for f in [
        "xenium_qc",
        "xenium_neighbors",
        "spots_qc",
        "if_specimen",
        "dcc_qc",
        "moran",
        "image_qc",
        "akoya_roi",
    ]
}
out = []
for r in registry:
    p = r["project"]
    tag = p.split("/")[-1]
    c = [z for z in a if z["project"] == p]
    xs = [t[p] for t in tabs.values()]
    reason = notes.get(tag, "")
    if p == bio:
        reason = "130 个 Xenium 区域，3 个配套扫描标注文件。无独立可验证的患者键与成像像素配准。"
    if p.startswith("HCA/"):
        reason = (
            "观察到与 GSE206621 重合的样本编号，仅保留来源。"
            if "6137c3" in p
            else "待解析跨平台样本与供者映射，已排除明确非人源文件，未以文库代替患者。"
        )
    if c:
        status = "modeled"
        reason = reason or "分组与样本依据见 units.tsv 和相应脚本。"
    elif sum(xs) > tabs["dcc_qc"][p] or tag in ("GSE297924", "GSE326094", "E-MTAB-17297"):
        status = "descriptive" if sum(xs) else "archive_only"
        reason = reason or "已作空间技术统计，缺少经核实的每组至少三份独立标本。"
    elif tabs["dcc_qc"][p]:
        status = "probe_QC"
        reason = reason or "已计数 RTS 探针。缺乏充分验证的靶标或供者分区映射。"
    elif r["status"] in ("modeled_now", "modeled_prior", "descriptive_prior", "descriptive_now"):
        status = "previous"
        reason = r["reason"]
    else:
        status = "hold"
        reason = reason or r["reason"]
    out.append(
        [
            p,
            r["modality"],
            r["disease_ids"],
            r["status"],
            status,
            reason,
            len(files[p]),
            sum(z["file_id"] in sourceids for z in files[p]),
            len(c),
            sum(int(z["n_tests"]) for z in c),
            *xs,
            r["url"],
        ]
    )
write(
    "registry.tsv",
    "project modality disease_ids previous status basis files staged contrasts tests "
    + " ".join(tabs)
    + " url",
    out,
)
print(Counter(r[4] for r in out))
print([r[0] for r in out if r[4] == "hold"])
