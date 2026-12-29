from shared import *
from html import escape as e
from math import log10
import statistics

c = db(root / "bulk_contrasts.sqlite")


def sql(s, *args):
    return [dict(a) for a in c.execute(s, args)]


def row(*v):
    return sql(*v)[0]


prog = {x["program"]: x["zh"] for x in rd("scripts/programs.tsv")}
colors = re.findall("#[0-9A-F]{6}", Path("../HiMOHub_palette.R").read_text())
vio, light, pale, orange, teal, yellow, leaf, blue, slate, lime, grey, rose, red, med, cyan, sky = (
    colors[:16]
)
muted = "#536981"
ink = "#132D42"
out = [
    """<!doctype html><html lang="zh"><meta charset="utf-8"><title>HiMOHub · 跨疾病炎症证据</title>
<style>
@page{size:1200px 790px;margin:0}
*{box-sizing:border-box}
body{background:#e7eef2;margin:0;font:17px/1.56 Arial,"Droid Sans Fallback",sans-serif;color:#132D42;font-variant-numeric:tabular-nums}
section{margin:22px auto;background:white;width:1200px;height:790px;position:relative;break-after:page;padding:36px 50px 30px;box-shadow:0 7px 20px #1931480c}
section:last-of-type{break-after:auto}
header,footer,.row{display:flex;justify-content:space-between;align-items:center}
header{font-weight:700;color:#276D9F;letter-spacing:1px;font-size:15px}
header span{letter-spacing:0;color:#536981;font-weight:400}
h1{font-size:34px;margin:17px 0 3px;letter-spacing:.2px;line-height:1.36}
h2{font-size:19px;margin:0 0 8px;letter-spacing:.2px}
i{font-style:normal;background:#eaf2f8;color:#276D9F;padding:4px 8px;margin-right:9px;font:bold 15px Arial;border-radius:4px}
p{margin:7px 0 13px;font-size:16px;line-height:1.65}
.lead{font-size:18px;color:#536981;margin:0 0 22px}
.grid{display:grid;grid-template-columns:1.25fr 1fr;gap:34px}
article{border-top:2px solid #cedce6;padding-top:14px;min-width:0}
.small,footer{font-size:14px;color:#536981}footer{position:absolute;bottom:23px;left:50px;right:50px;border-top:1px solid #d8e3ea;padding-top:10px}
table{border-collapse:collapse;width:100%;font-size:15px;line-height:1.35}
td,th{border-bottom:1px solid #dde6eb;padding:7px 6px;text-align:right}
td:first-child,th:first-child{text-align:left}th{font-size:13px;color:#536981;font-weight:400}
.heat{border-spacing:3px;border-collapse:separate;font-size:14px}
.heat td{border:0;text-align:center;padding:5px 4px;min-width:42px}.heat td:first-child{text-align:left;white-space:nowrap;padding-left:0}
.heat th{text-align:center;padding:4px 0}
.heat th:first-child{text-align:left}
.note{background:#f0f6fa;border-left:4px solid #276D9F;font-size:16px;padding:13px 16px;margin:14px 0 20px}
svg{display:block;width:100%;font-family:Arial,"Droid Sans Fallback",sans-serif}
.bar{display:grid;grid-template-columns:120px auto 48px;align-items:center;gap:9px;font-size:15px;margin:9px 0}
.bar div{height:14px;background:#f0f4f7}.bar b{display:block;height:100%}
.bar span{text-align:right}
strong{font-size:26px;font-weight:600;display:block;color:#276D9F}
.stats{display:flex;gap:35px;font-size:15px;color:#536981;margin-bottom:16px}
h2:not(:first-child){margin-top:21px}
select{font-size:15px;padding:5px;border-radius:5px;border:1px solid #b8cbd9;background:#fff;color:#132d42}
button{background:#e8f1f7;color:#276d9f;border:0;font-weight:bold;font-size:15px;border-radius:5px;padding:7px 12px;margin-right:6px;cursor:pointer}
button.active{background:#276D9F;color:white}
section:nth-of-type(1) .bar{margin:6px 0}section:nth-of-type(4) td,section:nth-of-type(4) th{padding:5px 5px}section:nth-of-type(4) p{margin:6px 0;line-height:1.5}section:nth-of-type(4) .note{margin:8px 0 0;padding:10px 14px}section:nth-of-type(4) h2:not(:first-child){margin-top:12px}
@media print{body{background:white;print-color-adjust:exact;-webkit-print-color-adjust:exact}section{margin:0;box-shadow:none}}
</style><body>"""
]


def start(i, label, title, desc, split="1.25fr 1fr"):
    out.append(
        f'<section><header>HiMOHub　 /　{label}<span>人类炎症多组学　 ·　 第 5 步研究图稿　　{i:02d} / 06</span></header><h1>{title}</h1><p class="lead">{desc}</p><div class="grid" style="grid-template-columns:{split}"><article>'
    )


def end(where, remark="不同分析的计数不可相加"):
    out.append(
        f"</article></div><footer><span>{where}</span><span>{remark}</span></footer></section>"
    )


def col():
    out.append("</article><article>")


def h(letter, z):
    out.append(f"<h2><i>{letter}</i>{z}</h2>")


def p(z):
    out.append("<p>" + z + "</p>")


def note(z):
    out.append('<div class="note">' + z + "</div>")


def sub(z):
    out.append('<div class="small">' + z + "</div>")


def table(header, rows):
    out.append(
        "<table><tr>"
        + "".join(f"<th>{x}</th>" for x in header)
        + "</tr>"
        + "".join("<tr>" + "".join(f"<td>{x}</td>" for x in r) + "</tr>" for r in rows)
        + "</table>"
    )


def stats(items):
    out.append(
        '<div class="stats">'
        + "".join(f"<div><strong>{v}</strong>{x}</div>" for v, x in items)
        + "</div>"
    )


def bars(items, top, co=blue):
    for x, a in items:
        out.append(
            f'<div class="bar"><label>{x}</label><div><b style="width:{100 * a / top:.2f}%;background:{co}"></b></div><span>{a}</span></div>'
        )


def draw(w, H, stuff):
    out.append(f'<svg viewBox="0 0 {w} {H}">' + "".join(stuff) + "</svg>")


def text(x, y, z, size=14, anchor="start", col=ink):
    return (
        f'<text x="{x}" y="{y}" font-size="{size}" fill="{col}" text-anchor="{anchor}">{z}</text>'
    )


def line(x, y, u, v, col="#d5e2ea", s=1):
    return f'<line x1="{x}" y1="{y}" x2="{u}" y2="{v}" stroke="{col}" stroke-width="{s}"/>'


def dot(x, y, r, color):
    return f'<circle cx="{x}" cy="{y}" r="{r}" fill="{color}"/>'


def forest(items, limits, ticks, width=565, step=35):
    L, U = limits
    X = lambda x: 135 + (x - L) / (U - L) * (width - 203)
    H = step * len(items) + 34
    a = []
    for v in ticks:
        a += [
            line(X(v), 4, X(v), H - 30, muted if v == 0 else "#e1e9ee"),
            text(X(v), H - 10, v, 13, "middle", muted),
        ]
    for j, (name, r) in enumerate(items):
        y = j * step + step * 0.5
        v = r["effect"]
        color = red if v > 0 else blue
        a += [
            text(1, y + 5, name, 15),
            line(X(max(L, r["lo"])), y, X(min(U, r["hi"])), y, color, 2.6),
            dot(X(v), y, 5, color),
            text(width - 2, y + 5, f"{v:+.2f}", 15, "end"),
        ]
    draw(width, H, a)


def heat(items, cols, lim):
    out.append(
        '<table class="heat"><tr><th>疾病及取材</th>'
        + "".join(f"<th>{v}</th>" for v in cols)
        + "</tr>"
    )
    for name, vals in items:
        out.append(f"<tr><td>{name}</td>")
        for v, s, info in vals:
            if v == None:
                out.append('<td style="background:#eff3f6;color:#8193a0">·</td>')
                continue
            col = red if v > 0 else blue
            alpha = min(1, abs(v) / lim)
            out.append(
                f'<td title="{info}" style="background:{col}{round(245 * alpha):02X};color:{"#fff" if alpha > 0.7 else ink};font-weight:{700 if s else 400}">{v:.1f}{"*" if s else ""}</td>'
            )
        out.append("</tr>")
    out.append("</table>")


start(
    1,
    "范围与设计",
    "同一个项目可以回答不同问题，独立证据按来源计算",
    "只复用已公开的人体数据。横断面、病灶内对照和纵向治疗分开建模。",
)
h("A", "表达图谱的纳入范围")
stats([("471", "GEO 项目"), ("654", "表达比较"), ("4,766", "基因集效应"), ("49", "涉及疾病")])
sub("疾病对参考组中，按系统统计可进入组织合并分析的比较数")
r = sql(
    """select system,count(*) n from atlas_contrasts join atlas_disease using(disease_id) where design='case_ref' and compartment!='unpooled' group by system order by n desc"""
)
bars([(v["system"][:8], v["n"]) for v in r], r[0]["n"])
note(
    "274 个病例与参考组比较来自 226 个项目。按项目、复用关系及共享样本合并后，有 215 个来源组，涉及 37 种疾病。"
)
col()
h("B", "每种分析使用自己的分母")
table(
    ["模块", "分析范围", "统计单位"],
    [
        ["共同表达模式", "96 个来源组", "4,708 份病例记录"],
        ["细胞来源", "11 种疾病", "78 个主要模型"],
        ["跨组学", "13 组问题", "211,911 项检验"],
        ["遗传支持", "115 个候选", "94 个有共定位检验"],
        ["配对治疗", "33 个项目", "70 个 RNA 比较"],
    ],
)
h("C", "怎样处理重复和混杂")
p("同一患者重复活检先在组内求均值。GSE53306 的 16 份活动期结肠炎样本合并为 12 人。")
p(
    "GSE182740 与 GSE78097 重用 6 份对照，按同一来源处理。单核细胞、外周血单个核细胞（PBMC）和全血分别标注。"
)
sub("无法核实患者标识时保留样本单位。每个来源组代表已识别的依赖关系，仍可能存在未公开的重叠。")
end("atlas/contrasts.tsv　·　label_audit.tsv　·　representatives.tsv", "本页限定第 5 步分析范围")
start(
    2,
    "跨疾病分型",
    "四组表达程序在至少三种疾病中同向升高",
    "逐一剔除来源组后，髓系炎症、趋化、干扰素和细胞周期仍通过校正。",
    "1.55fr 1fr",
)
h("A", "代表性疾病及组织的平均效应")
ms = sql("select * from atlas_meta where design='case_ref'")
mat = {(x["disease_id"], x["compartment"], x["program"]): x for x in ms}


def hm(id, t, p):
    r = mat.get((id, t, p))
    return (
        (r["effect"], r["both"], f"k={r['k']}  q={r['q']:.3g}  I²={r['I2']:.0f}%")
        if r
        else (None, 0, "")
    )


lst = [
    ("01.01", "Synovium", "类风湿 · 滑膜"),
    ("01.02", "Blood", "狼疮 · 血液"),
    ("02.01", "Colon", "克罗恩病 · 结肠"),
    ("02.01", "Ileum", "克罗恩病 · 回肠"),
    ("02.02", "Colon", "溃疡性结肠炎 · 结肠"),
    ("02.02", "Blood", "溃疡性结肠炎 · 血液"),
    ("03.01", "PBMC", "哮喘 · PBMC"),
    ("06.01", "Skin", "银屑病 · 皮肤"),
    ("06.02", "Skin", "特应性皮炎 · 皮肤"),
    ("06.06", "Skin", "化脓性汗腺炎 · 皮肤"),
    ("08.01", "Gingiva", "牙周炎 · 牙龈"),
    ("09.01", "Blood", "脓毒症 · 血液"),
]
heat(
    [(n, [hm(id, t, u) for u in prog]) for id, t, n in lst],
    ["IFN", "MHC II", "趋化", "细胞毒", "基质", "连接", "周期", "髓系"],
    1.5,
)
sub(
    "红色为升高，蓝色为降低，圆点表示可用来源不足。星号要求合并效应和至少两个来源同向两项检验的 q 均小于 0.05，且逐来源剔除后方向稳定。悬停可看来源数及异质性。"
)
col()
h("B", "不同研究能否重现相同分组")
table(
    ["类别数", "轮廓系数", "留出 ARI", "组内中心化 ARI"],
    [
        [x["k"], f"{x['silhouette']:.3f}", f"{x['median_ari']:.3f}", f"{x['within_ari']:.3f}"]
        for x in sql("select * from atlas_stability")
    ],
)
p(
    "5 折按研究来源留出。在留出研究中独立聚类，与训练中心指派的分组比较。来源内重新中心化后分组变化明显。"
)
note(
    "保留连续评分。第一轴解释 26.5% 的相对模式变异，细胞毒性与抗原呈递偏向一端，基质和上皮连接偏向另一端。"
)
sub("更严格地要求三个组织类别各有两种疾病支持时，8 组程序均未通过。")
end(
    "atlas/meta.tsv　·　shared_worst.tsv　·　stability.tsv", "病例减参考组　·　研究内基因标准分均值"
)
start(
    3,
    "细胞来源与遗传支持",
    "同一细胞群的占比与群内表达可以同时升高",
    "狼疮性肾炎肾小球中，巨噬细胞与单核细胞合计占比增加 6.01 个百分点，95% CI 为 2.87 至 9.14。",
)
h("A", "肾小球单核及巨噬细胞内表达变化")
k = sql(
    """select * from cells_renal_focus where disease_id='07.02' and region='glomerular' and cell='MAC_and_Mono' and all_q05_same_sign=1 order by effect desc"""
)
forest([(z["gene"], z) for z in k], (-0.1, 4.2), [0, 1, 2, 3, 4], step=32)
sub(
    "横轴为 log₂ 倍数变化和 95% CI。表达分析纳入 13 对 4 人，比例分析为 16 对 6 人。显示四种分析设置下方向一致且均通过的基因。"
)
p(
    "LAPTM5 在该细胞群内升高 1.56。肾小球与球周的区域交互 q 为 0.553，尚不能确定这种升高是否集中在肾小球。"
)
h("B", "跨组织结果依赖队列构成")
p("196 个基因与谱系组合通过两组织同向检验。去掉肠道后，没有组合通过。去掉血液后，仍有 48 个。")
col()
h("C", "克罗恩病的回肠与血清")
table(
    ["ROBO2", "病例 / 参考", "变化"],
    [
        ["IBDverse 回肠上皮", "37 / 197", "−1.97"],
        ["另一回肠上皮项目", "35 / 35", "−1.92"],
        ["儿童血清 SomaScan", "12 / 24", "−0.67"],
    ],
)
p(
    "RNA 用 log₂ 倍数变化，血清用 log₂ RFU 差。全量联合检验仅这一项通过，q = 0.028。血清仅一个适配体，不能确定蛋白来自哪类细胞。"
)
h("D", "同一遗传信号也支持其他基因")
table(
    ["最大 H4", "克罗恩病", "IBD", "溃疡性结肠炎"],
    [
        [
            z,
            *[
                f"{row('select best_h4 from genetic_alternatives where gene=? and trait=?', z, t)['best_h4']:.3f}"
                for t in ["CD", "IBD", "UC"]
            ],
        ]
        for z in ["SLC22A5", "P4HA2"]
    ],
)
p("115 个候选中，仅 SLC22A5 达到 H4 ≥ 0.8。相同表型的同一 GWAS 位点也支持 P4HA2，不能唯一归因。")
end(
    "cells/renal_focus.tsv　·　bridge/hits.tsv　·　genetic/alternatives.tsv",
    "不同队列比较方向，独立列出量纲",
)
start(
    4,
    "口腔留出分析",
    "换成牙龈炎对照后，唾液 CLU 的差异不再显著",
    "口腔数据未参与本轮分型训练。以往筛选 104 个候选时使用过牙周炎数据，因此不把全部结果称为外部验证。",
)
h("A", "牙周炎牙龈的趋化程序")
items = sql(
    "select * from atlas_representatives where disease_id='08.01' and program='Chemokines' and compartment='Gingiva' and design='case_ref' order by effect"
)
forest(
    [(v["project"][4:], v) for v in items] + [("合并估计", mat["08.01", "Gingiva", "Chemokines"])],
    (-2.4, 2.2),
    [-2, -1, 0, 1, 2],
    step=28,
)
sub("病例减参考组的标准分差及 95% CI。每个研究来源只保留一个比较。GSE223328 代表 EBV 阴性亚组。")
p("五个来源中四个方向向上，合并效应 +0.74，I² 为 67%，两项检验校正后均未通过。")
h("B", "另一项唾液随访中的 S100A8")
s = sql(
    "select * from therapy_other_marker_tests where gene='S100A8'and project like '%043901%'order by contrast"
)
table(
    ["访视减基线", "配对人数", "log₂ LFQ 差", "FDR"],
    [[v, "10", f"{r['effect']:.2f}", f"{r['fdr']:.4f}"] for v, r in zip(["第 1 月", "第 6 月"], s)],
)
sub("PXD043901 的两次访视来自同一组人。")
col()
h("C", "CLU 在各类材料中的方向")
table(
    ["来源", "比较", "变化"],
    [
        ["牙龈内皮细胞", "病例与健康者", "−1.50"],
        ["牙龈血管壁细胞", "病例与健康者", "−3.46"],
        ["唾液蛋白 SRM", "侵袭性与健康者", "−2.15"],
        ["唾液蛋白 SRM", "慢性与健康者", "−2.91"],
        ["唾液蛋白 SRM", "牙龈炎与健康者", "−1.84"],
    ],
)
p("上两行为细胞内 RNA，后三行为蛋白信号，量纲不同。与健康者比较，牙龈炎的唾液 CLU 也下降。")
h("D", "直接以牙龈炎为对照")
table(
    ["牙周炎类型", "例数", "差值", "校正 q"],
    [["侵袭性", "18 / 18", "−0.30", "0.884"], ["慢性", "15 / 18", "−1.06", "0.286"]],
)
note("CLU 的组内 q 为 0.028，全局 q 为 1。尚无证据证明该信号具有牙周炎特异性。")
end(
    "bridge/oral_bridge.tsv　·　saliva_specificity.tsv　·　therapy/other_marker_tests.tsv",
    "PXD007535　·　沿用原研究分组名称",
)
start(
    5,
    "纵向治疗",
    "银屑病皮损中的干扰素变化未在全血中同步出现",
    "E-MTAB-14509 同一批 60 人，两种材料均有基线和第 12 周数据。共同背景为 14,400 个基因。",
)
h("A", "皮损变化减全血变化，单位为百分位点")
A = sql('select * from atlas_paired_tissue where week=12 and "group"="combined" order by effect')
names = {**prog, "signed104": "104 基因方向分"}
forest([(names[z["program"]], z) for z in A], (-34, 12), [-30, -20, -10, 0, 10], step=32)
sub(
    "点为同人变化差的均值，横线为 95% CI。各材料分别对共同基因排序。104 个候选中有 95 个在两种材料均可测。"
)
p("九个分数中，皮损与全血变化的相关性均未通过多重校正。群体均值差与个体相关回答不同问题。")
col()
h("B", "第 12 周干扰素评分的变化")
table(
    ["治疗", "人数", "皮损", "全血"],
    [
        ["阿达木单抗", "28", "−26.64", "+0.17"],
        ["乌司奴单抗", "32", "−26.34", "−0.47"],
        ["合计", "60", "−26.48", "−0.17"],
    ],
)
note(
    "两种材料的变化差为 −26.31 个百分位点，95% CI 为 −31.72 至 −20.90。调整用药分组后，秩相关为 −0.026。"
)
h("C", "安慰剂对照提供另一种证据")
p(
    "GSE201827 中，38 名接受司库奇尤单抗者与 24 名安慰剂对照者的皮损干扰素变化差为 −13.06 个百分位点。置换检验 q = 0.00033。"
)
p(
    "该项目参与过候选筛选。独立复现另用三个治疗来源，逐一剔除后保留下来的项目为干扰素、细胞周期和 104 基因方向分。"
)
end(
    "atlas/paired_tissue.tsv　·　paired_cor.tsv　·　therapy/controlled.tsv",
    "疗程内变化不能直接作疗效预测",
)
start(
    6,
    "数据库与科研智能体",
    "从结果回到原研究，检查结论对数据选择的依赖",
    "本地只读接口支持基因、疾病、表达程序、治疗、比较编号和剔除来源后重算。下方可切换示例。",
)
h("A", "选择证据问题")
cases = [
    (
        "ROBO2",
        "回肠上皮和血清是否同向变化？",
        "两项回肠上皮研究与儿童血清中均下降。全局 q 为 0.028。",
        "P368、P144、P429",
        "血清检测只有一个适配体。不同队列的同向变化无法确定血清蛋白的组织来源。",
    ),
    (
        "SLC22A5",
        "共定位能否确定唯一基因？",
        "克罗恩病中最大 H4 为 0.931。P4HA2 在相同信号下也有较高支持。",
        "genetic/alternatives.tsv",
        "该结果与多个解释相容，不能唯一归因，也不能把肠道共定位直接用于银屑病。",
    ),
    (
        "LAPTM5",
        "表达变化是否只来自细胞增多？",
        "狼疮性肾炎肾小球中，单核及巨噬细胞占比上升。该群内的表达也升高。",
        "GSE294965　·　模型 121",
        "表达模型只含 4 名合格对照。由同一研究重聚合，不能作为独立队列复现。",
    ),
    (
        "CLU",
        "能区分牙周炎与牙龈炎吗？",
        "两类牙周炎与牙龈炎比较，校正 q 分别为 0.884 和 0.286。",
        "PXD007535　·　99 项比较",
        "不能仅凭与健康者的差异断言疾病特异性。",
    ),
    (
        "空查询",
        "不存在的标记会得到什么？",
        "测试词 ZZZNOTAGENE12345 返回 no_eligible_records。",
        "report/test_cases.tsv",
        "不赋予作用方向，不将空结果写成没有生物学作用。",
    ),
]
out.append(
    "<div>"
    + "".join(
        f'<button class="{"active" if i == 0 else ""}" onclick="show({i})">{x[0]}</button>'
        for i, x in enumerate(cases)
    )
    + "</div>"
)
for i, (_, a, b, u, lim) in enumerate(cases):
    out.append(
        f'<div class="example" style="display:{"none" if i else "block"};height:194px"><h2 style="margin-top:17px">{a}</h2><p>{b}</p><div class="small">{u}</div><p style="color:#536981">{lim}</p></div>'
    )
h("B", "排除来源后重算银屑病皮肤 IFN 效应")
rr = list(rd("report/recompute.tsv"))
table(
    ["纳入范围", "来源数", "均值", "95% CI"],
    [
        [l, r["k"], f"{float(r['effect']):.2f}", f"{float(r['lo']):.2f} 至 {float(r['hi']):.2f}"]
        for l, r in zip(["全部", "剔除 GSE121212"], rr)
    ],
)
sub("每次剔除整个来源组。两次估计方向相同，来源间异质性仍高。")
col()
h("C", "结果追溯与校验")
stats([("115", "数据表"), ("23", "自动核查项"), ("4,766", "R 独立复算")])
table(
    ["环节", "核查内容"],
    [
        ["来源", "项目号、样本复用、平台与校验值"],
        ["分组", "病例对照、成对访视、组织限制"],
        ["统计", "效应量、区间、校正范围"],
        ["重算", "排除来源、最少来源数限制"],
        ["无匹配", "保留空状态及适用边界"],
    ],
)
note("23 项均通过，覆盖查询与统计流程。尚未评估开放式自然语言问答的正确率。")
p("基因检索示例")
out.append("<code>python3 scripts/query.py gene ROBO2</code>")
end(
    "bulk_contrasts.sqlite　·　scripts/query.py　·　report/test_cases.tsv",
    "离线示例　·　数据截至本次冻结版本",
)
out.append(
    """<script>function show(i){document.querySelectorAll('.example').forEach((z,j)=>z.style.display=i===j?'block':'none');document.querySelectorAll('button').forEach((b,j)=>b.classList.toggle('active',i===j))}</script></body></html>"""
)
Path("report/bulk_contrasts.html").write_text("".join(out))
