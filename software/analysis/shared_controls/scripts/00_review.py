"""Reconcile first-round H5AD inventory with the decisions in this release."""

from atlasio import *
from collections import Counter

old = {r["tag"]: r["job"] for r in rows(P3 / "analysis/summary.tsv")}
current = list(rows("scripts/cohorts.tsv"))
out = []
memo = {
    "6d2d1a": "AD_skin 已用病灶，本版重新选完整配对，病灶供者不重复累加",
    "7f23ac": "登记包含血液和直肠，只取回肠，活动分层比较与病例对正常比较共享炎症组",
    "ae9020": "按源文件实际 AD 和 PD 标签重新归类为 04.03 与 04.04。双重核实对照，按年龄区间截取，复用对照",
    "6083fd": "仅取 Martin2019 原始观测，同一克罗恩病患者炎症与邻近部位对比",
    "9ff15c": "对照均为复用手术标本，病例为活检，仅比较两种心肌炎活检亚型",
    "2a4992": "仅取 ERA 与 HC1 共同批次第 0 天，排除风险组",
    "a7bbd6": "2 名牙髓炎患者、1 名正常对照，只有描述性结果",
    "03ae2c": "GEO 压缩 H5AD 的 raw/X，核对 GRCh38 和 12 个人肝供者编码",
    "2c0b57": "暂停。GSE303481 登记 11 名病例和 4 名对照，H5AD 标签为 12 和 3，无法唯一调和",
    "dd71cc": "仅 2 名原发性胆汁性胆管炎供者，主要原始记录为其他疾病",
    "ab138f": "仅 2 名原发性胆汁性胆管炎供者，主要原始记录为其他疾病",
    "dfef7c": "脑组织仅 1 位 COPD 共病供者",
    "ab2673": "两组脑区和疾病背景不匹配",
    "3fbcec": "与第一批 COPD_bronchi 元数据、行数及分组重合，未另计",
    "6d5e9e": "与本批 GSE118257 的样本数和细胞数吻合，采用 GEO 来源",
    "57ef2a": "大队列中 Kaminski_2020 与 GSE136831 的分组重叠，按 GEO 建模",
    "b151d6": "按原始观测限制后各部位可用健康对照少于 3 人",
    "e4a43d": "登记脓毒症，实际疾病标签为新冠和流感，不转用",
    "858651": "本轮不合并多组织及重复来源的肠道发育数据",
}
for r in rows(P3 / "inventory/files.tsv"):
    if r["format"] != "h5ad":
        continue
    key = r["file_id"][:6]
    proj = r["projects"]
    jobs = [x["job"] for x in current if x["tag"] == key]
    if key in memo:
        note = memo[key]
    elif proj == "GEO/GSE204762":
        note = "与 AD_skin 相同研究，优先使用已有标准化来源做配对"
    elif key in ("ecd1ef", "cf80b7", "afdaba"):
        note = "Kong 结肠各部位的原始病例不足，未跨部位拼接"
    elif jobs:
        note = "组别及协变量见 scripts/cohorts.tsv"
    elif key in old:
        note = "首批已收录"
    elif r["disposition"] not in ("screened", "subset_review"):
        note = "保留原有复用或文件限制"
    else:
        note = "仅沿用前期元数据或结构抽查，等待进一步核对"
    out.append(
        dict(
            file_id=r["file_id"],
            project=proj,
            filename=r["name"],
            registered_stage=r["source_registry_state"],
            screen=r["disposition"],
            primary_rows=r["primary_rows"],
            donor_codes=r["h5_donor_codes"],
            previous=old.get(key, ""),
            current="|".join(jobs),
            note=note,
        )
    )
assert len(out) == 144 and {r["file_id"][:6] for r in out if r["current"]} == {
    r["tag"] for r in current
}
save("inventory/h5ad_review.tsv", out)
js(
    "logs/review.json",
    dict(
        H5AD=len(out),
        selected_H5AD=sum(bool(x["current"]) for x in out),
        prior_or_now=sum(bool(x["current"] or x["previous"]) for x in out),
    ),
)
