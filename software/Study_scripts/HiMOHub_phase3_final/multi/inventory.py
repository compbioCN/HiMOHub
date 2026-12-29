from hlib import *
from collections import Counter, defaultdict

nd = defaultdict(list)
for a in read("summary.tsv"):
    nd[a["project"]].append(a["contrast"])
for z in read("gland_donors.tsv"):
    if z["status"] == "case":
        nd[z["project"]] = ["SS_visium_immune_high_vs_low"]
prior = {
    "GSE206391": "阶段 3 皮损配对",
    "GSE202011": "3b 皮损配对",
    "GSE237120": "3b 肺淋巴滤泡",
    "GSE317366": "3b IBD 血清",
    "GSE197546": "3b 幼年关节炎",
    "PXD007535": "3b 唾液 SRM",
    "PXD043901": "3b 唾液 LFQ",
}
desc = {
    "GSE206621": "3b 口腔切片，技术重复和单一 FFPE 对照",
    "GSE347797": "3b 滑膜测点，切片数量不等于患者数",
    "PXD055509": "3b 口腔三人三体液检出评估",
}
holds = {
    "GSE228953": "核对 Series_overall_design 明确是关节滑膜 bulk RNA，18 人，非空间。需改派至 bulk。",
    "GSE256426": "20 份脑脊液均为未经 DMT 治疗的 MS，无健康对照。",
    "GSE32543": "含小鼠和人血清，需先按物种拆分，再检查抗体反应值。",
    "GSE292993": "与 GSE237120 的 DSP 载玻片编号存在交叉，需先按患者、ROI 排查重复。",
    "PXD026401": "复发、缓解和溃疡每组 3 个强度列，患者、样本池、技术重复及配对关系待核对。",
    "PXD028922": "泪液 4 列、唾液 5 列 H/L 比值，无法从列号判定独立个体及标记交换方向。",
    "PXD026189": "谱图计数与应答组多访视附表需核对个体及批次，避免仅提取差异项。",
    "PXD069517": "28 人粪便宏蛋白的样本、代码、宿主和微生物蛋白可查，尚未确认同研究对照。",
    "PXD083045": "结果工作表给出分组缺失率，缺少逐人可拟合的定量值。",
    "OMIX016305": "蛋白基因矩阵列头为仪器路径，需样本分组键。",
    "OMIX018688": "RAR 归档，需纵向个体键和用药时间核定。",
    "OMIX004638": "4 个工作簿含血清和粪便，MXC、MXH 等编码未能可靠映射。",
    "OMIX016221": "42 份 CD 标本含技术重复，5 份对照来自癌症切除组织，不作健康对照。",
    "MTBLS524": "14 个代谢特征的 58 个测量列没有可用定量值。",
    "ST001121": "43 份间质性膀胱炎标本无可匹配的对照组。",
    "ST004138": "前后访视使用同一受试者字段值 6219，不能以此建立配对。",
    "Zenodo 16995699": "空间切片归档与同项目 NPX 的配对关系尚未解析，避免按文件名推断患者。",
    "Zenodo 10811145": "FCS 压缩包、面板与样本表需进一步核对门控及逐患者分母。",
    "IBDome": "需对数据库快照中的受试者、临床访视和蛋白测定建立唯一键。",
    "S-BIAD3788": "共享 Xenium、扫描和分割文件尚需图像配准及供者键，不拆为独立研究。",
    "JCI165616": "需核验各图表组别、共享对照和是否仅包含筛选特征。",
    "s41467-025-65154-8": "多次随访的 CSF RFU 值需逐人访视和批次键。",
}


def state(p, m, files, n):
    code = p.split("/")[-1]
    names = " ".join(files).lower()
    if p in nd and not (code == "Zenodo 16995699" and m == "空间转录组"):
        return "modeled_now", (
            "同一唇腺空间研究，上下四分位配对"
            if p.startswith("CELLxGENE/")
            else f"{len(nd[p])} 个比较，见 contrasts.tsv"
        )
    if p.startswith("Allen Institute/"):
        return "modeled_prior", "阶段 3 和 3b 分析同源不同分组"
    if code in prior:
        return "modeled_prior", prior[code]
    if code in desc:
        return "descriptive_prior", desc[code]
    if code == "GSE345981":
        return (
            "descriptive_now",
            "16 个配对 RNA+ADT 文库。病例与健康对照来自不同批次，只作样本内比较。",
        )
    if code == "Zenodo 10117707":
        return "descriptive_now", "3 人 4 区域，保留标记事件原坐标分箱，未建立细胞分割及对照关系。"
    if code in holds:
        return ("reclassify" if code == "GSE228953" else "hold"), holds[code]
    if m.startswith("病理"):
        return "review", "同源空间切片图与测点需要一一配准和组织分区。"
    if m.startswith("单细胞表面"):
        return "review", "需独立解析抗体面板、细胞条码、背景对照和样本键。RNA 处理不代表完成 ADT。"
    if m.startswith("荧光"):
        return "review", "混合 RDS 和压缩文件需拆分流式、单细胞及临床访视标识。"
    if m.startswith("质谱蛋白"):
        return "review", "需核查蛋白组、肽段及定量单位，与受试者或技术重复逐列匹配。"
    if m.startswith("靶向"):
        return "review", "待核实抗原、抗体或蛋白靶标类别及平台校正、病例对照定义。"
    assert m == "空间转录组", (p, m)
    if p.startswith("HCA/"):
        return "review", "混合技术归档，先排查与 GEO 等镜像来源及重复供者。"
    if n and n < 4:
        return "review", f"仅 {n} 条 GSM，需确认是否有内嵌供者及分区注释。"
    if ".dcc" in names or "dsp-" in names or "q3" in names:
        return "review", "DSP/ROI 数据需核对探针面板、区域门控及患者键，再按人汇总。"
    if "boundaries" in names or "cosmx" in names or "xen" in names or "tx_file" in names:
        return "review", "原位细胞坐标需连接表达矩阵、分割及患者键。"
    if "positions" in names or "mtx" in names or "feature_bc" in names or "spaceranger" in names:
        return "review", "测点与组织位置文件需同切片匹配，待核对供者、组别及重复切片。"
    return "review", "尚未建立区域矩阵与供者、分组及组织配对之间的可追溯映射。"


projects = rows(
    "select distinct p.project,p.modality,s.disease_ids,s.title,s.study_url,s.review_flags,s.geo_registrations from project_modalities p join studies s using(project) order by p.project,p.modality"
)
out = []
files = defaultdict(dict)
sample = Counter()
for r in rows(
    "select distinct project,file_id,name,disposition,expected_bytes from v_project_files order by 1,2"
):
    files[r[0]][r[1]] = r[2:]
for p, n in rows("select project,count(distinct sample_id) from geo_samples group by project"):
    sample[p] = n
for p, m, d, title, url, flag, regs in projects:
    if not m.startswith(
        (
            "空间",
            "质谱蛋白",
            "靶向蛋白",
            "代谢组",
            "脂质组",
            "单细胞表面",
            "病理",
            "质谱流式",
            "荧光流式",
        )
    ):
        continue
    fs = files[p]
    status, reason = state(p, m, [z[0] for z in fs.values()], sample[p])
    out.append(
        [
            p,
            m,
            d,
            status,
            reason,
            len(fs),
            sum(z[1] == "screened" for z in fs.values()),
            sum(z[2] or 0 for z in fs.values()),
            sample[p] or "",
            title,
            url,
            flag,
            "|".join(nd[p]) if status == "modeled_now" else "",
        ]
    )
assert len(out) == 158 and set(nd) == {x[0] for x in out if x[3] == "modeled_now"}
write(
    "inventory.tsv",
    "project modality disease_ids status reason file_count screened_count expected_bytes geo_registrations title url flags contrasts",
    out,
)
print(len(out), len(set(x[0] for x in out)), Counter(x[3] for x in out))
