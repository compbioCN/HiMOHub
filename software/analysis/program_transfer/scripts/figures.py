from base import *
from html import escape as e
from math import log10
import statistics

colors = re.findall("#[0-9A-F]{6}", Path("../HiMOHub_palette.R").read_text())
vio, light, pale, orange, teal, yellow, leaf, blue, slate, lime, grey, rose, red, med, cyan, sky = (
    colors[:16]
)
muted = "#536981"
ink = "#132D42"
out = [
    """<!doctype html><html lang="zh"><meta charset="utf-8"><title>HiMOHub · 从正常参照到炎症程序</title>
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
        f'<section><header>HiMOHub　 /　{label}<span>人类炎症多组学　 ·　 第 6 步分析报告　　{i:02d} / 06</span></header><h1>{title}</h1><p class="lead">{desc}</p><div class="grid" style="grid-template-columns:{split}"><article>'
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
        + "".join(f"<div><strong>{v}</strong>{x}</div>" for x, v in items)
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


ss = [x for x in read("reference/sc_studies.tsv") if x["main"] == "1"]
assert (
    len(ss) == 11
    and sum(int(x["union_n1"]) for x in ss) == 287
    and sum(int(x["union_n0"]) for x in ss) == 333
)
programs = {a["program"]: a for a in read("atlas/programs.tsv")}
ann = {a["program"]: a for a in read("atlas/annotations.tsv")}
cn = dict(
    CD_ibdverse="克罗恩病 · 回肠",
    CD_ileum="克罗恩病 · 子集 A",
    CD_activity="克罗恩病 · 活动",
    SLE_blood="系统性红斑狼疮",
    RA_blood="类风湿关节炎",
    SS_gland="干燥综合征",
    JDM_blood="幼年皮肌炎",
    PD_gum="牙周炎",
    AD_skin="特应性皮炎",
    MAFLD_WBC="脂肪性肝病",
    IPF_lung_geo="特发性肺纤维化",
    CF_lavage="囊性纤维化",
    COPD_lung="慢阻肺",
)
lab = dict(
    explicit_healthy="明示健康",
    source_control="对照标注",
    source_normal="正常标注",
    mixed_symptomatic="含有症状者",
    surgical_tissue="手术组织",
    within_disease="非炎症 CD",
)
cell = {"T": light, "MonoMac": sky, "B": orange, "Epithelial": red}
lineage = {"T": "T 细胞", "MonoMac": "单核 / 巨噬", "B": "B 细胞", "Epithelial": "上皮细胞"}
program = "IR_Epithelial_05"
pair = "BM_T_04__BM_MonoMac_01"


def var(a, k="beta", l="lo", u="hi"):
    return dict(effect=float(a[k]), lo=float(a[l]), hi=float(a[u]))


out.append("""<style>
section:nth-of-type(5) .note{margin:9px 0 6px;padding:9px 14px}section:nth-of-type(5) h2:not(:first-child){margin-top:12px}header,footer{gap:12px}article{min-width:0}.small{line-height:1.52}.small b{color:#276d9f}
#view td,#view th{font-size:13px;padding:5px 4px}
.gene{font-size:14px;line-height:1.55;overflow-wrap:anywhere;padding:12px;background:#f0f6fa;margin-top:8px}
#view tr:hover{background:#f0f6fa}.chips{font-size:14px;color:#536981;margin-top:8px}
input{border:1px solid #b8cbd9;padding:6px;font-size:15px;border-radius:5px;width:120px}
</style>""")
start(
    1,
    "比较人群",
    "健康、无局部炎症和非病灶，各自回答什么问题？",
    "以供者为单位建立参照。病例与健康人的差距、同一疾病的局部活动差异，以及治疗后的残余表达需要分别估计。",
    "1.32fr 1fr",
)
h("A", "11 个单细胞主项目的实际供者构成")
order = sorted(ss, key=lambda z: -int(z["union_n0"]) - int(z["union_n1"]))
v = [
    text(140, 16, "参照", 14, "start", blue),
    text(205, 16, "病例", 14, "start", "#B0412C"),
    text(453, 16, "参照 / 病例", 13, "end", muted),
    text(485, 16, "参照来源", 13, "start", muted),
]
for i, z in enumerate(order):
    y = 40 + 31 * i
    n0 = int(z["union_n0"])
    n1 = int(z["union_n1"])
    factor = 0.95
    v += [
        text(0, y + 4, cn[z["contrast"]], 14),
        line(141, y, 141 + n0 * factor, y, sky, 13),
        line(141 + n0 * factor, y, 141 + (n0 + n1) * factor, y, red, 13),
        text(453, y + 4, f"{n0} / {n1}", 14, "end"),
        text(485, y + 4, lab[z["reference_class"]], 14),
    ]
draw(580, 381, v)
sub(
    "每个项目内按供者去重。年龄、治疗、取材与手术背景均可能影响差异。不同项目只核对到原始供者编号，无法排除重新编码。"
)
col()
h("B", "从全量清点到程序学习")
stats([("主模型", "78"), ("病例", "287"), ("参照", "333")])
p(
    "主模型共纳入 1,771,030 个细胞。程序分析聚焦 T、B、单核及巨噬、上皮四大类，覆盖 1,422,388 个细胞。先按供者和细胞大类汇总，再估计病例与参照的差异。"
)
note("只有 4 个主项目明确将参照标为健康。唾液腺参照中有 9 人有干燥症状，肺部手术组织也需单列。")
h("C", "组织与血液 bulk 参照台账")
stats([("已登记比较", "654"), ("病例对参照", "466"), ("明示健康", "263")])
p(
    "按原始标签分层。另行保留同一患者的非病灶、治疗前和疾病内部比较。24,549 个 GEO 样本号可追溯到原项目。"
)
end("reference / sc_studies · sc_models · bulk_models · bulk_units", "候选人数按每项比较重新计算")
start(
    2,
    "表达程序",
    "将参照供者分开后，哪些程序仍能找到对应项？",
    "用 3 至 7 个因子反复分解供者表达矩阵。先检查跨秩和重抽样稳定性，再把参照供者随机分成两组，重新选基因和拟合。",
)
h("A", "20 次拆分中，正常组与混合组匹配的次数")
v = []
for i, z in enumerate(read("atlas/disjoint.tsv")):
    k = z["program"]
    x = (i // 10) * 295
    y = 22 + 36 * (i % 10)
    n = int(z["matched"])
    w = int(z["recovered"])
    l = programs[k]["lineage"]
    v += [
        text(x, y + 4, k[3:], 14),
        line(x + 111, y, x + 251, y, "#ebf0f3", 13),
        line(x + 111, y, x + 111 + 7 * w, y, "#d0dce5", 13),
        line(x + 111, y, x + 111 + 7 * n, y, cell[l], 13),
        text(x + 280, y + 4, n, 14, "end"),
        line(x + 209, y - 11, x + 209, y + 10, ink),
    ]
draw(580, 368, v)
sub(
    "灰条表示在混合组中找回原程序的次数，彩色条表示同时在另一半正常供者中找到对应项的次数。黑线标出 14 次。两半不共享供者，不同轮次仍复用这批人。"
)
col()
h("B", "三个训练集，53 个候选程序")
table(
    ["来源", "训练方式", "数目"],
    [
        ["回肠 IR", "仅正常标注", "19"],
        ["回肠 IM", "正常和 CD", "20"],
        ["血液 BM", "正常和 SLE", "14"],
    ],
)
p("每个秩做 10 次初始化、12 次供者子抽样。每个程序固定前 30 个基因，后续项目沿用相同基因列表。")
h("C", "匹配结果对供者划分敏感")
stats([("共用参照时匹配", "18 / 20"), ("拆分后至少 14 次", "5 / 20")])
note("拆分检验固定为 5 个因子，训练人数也变小。未稳定找回的程序，仍可能在正常参照中表达。")
sub(
    "4 个免疫细胞程序带有明显上皮信号，已标记潜在混入。程序可能受亚型比例影响，不能直接定义新细胞类型。"
)
end("atlas / programs · matches · disjoint_runs · annotations", "同一回肠研究内的敏感性分析")
start(
    3,
    "回肠组织",
    "正常回肠中学到的上皮程序随局部活动增强",
    "IR_Epithelial_05 由 197 名正常标注供者的上皮表达学习。前列基因包括 DUOX2、NOS2 和 IRF1。左图每个点代表一名供者。",
    "1.27fr 1fr",
)
h("A", "IBDverse 的两个供者子集")
states = group(
    [z for z in read("atlas/state_scores.tsv.gz") if z["program"] == program], "subset", "state"
)
v = []
rng = np.random.default_rng(201)
Y = lambda t: 258 - 2.3 * t
for tick in range(0, 101, 20):
    v.extend([line(37, Y(tick), 565, Y(tick)), text(28, Y(tick) + 5, tick, 13, "end", muted)])
for ix, subid in enumerate(["B", "A"]):
    for j, (status, label, color) in enumerate(
        [("normal", "参照", sky), ("uninflamed", "无局部炎症", yellow), ("inflamed", "有炎症", red)]
    ):
        vv = np.array([float(a["score"]) for a in states[subid, status]])
        x = 83 + 85 * j + 268 * ix
        v.extend(dot(x + rng.uniform(-23, 23), Y(u), 2.5, color) for u in vv)
        v += [
            line(x - 24, Y(np.median(vv)), x + 24, Y(np.median(vv)), ink, 3),
            text(x, 281, label, 13, "middle"),
            text(x, 299, f"n = {len(vv)}", 13, "middle", muted),
        ]
    v += [
        text(
            168 + 268 * ix,
            15,
            "子集 " + subid + ("　正常参照用于训练" if ix == 0 else "　同计划留出供者"),
            14,
            "middle",
        )
    ]
draw(580, 311, v)
sub(
    "纵轴为基因表达百分位均值，范围 0 至 100，黑线为中位数。B 中无局部炎症 CD 与参照的调整差为 +8.4 分，A 为 +4.0 分，后者 95% 区间跨零。两组炎症与无炎症之差均为正。"
)
col()
h("B", "两项外部组织芯片的组间差与 95% CI")
ile = list(read("atlas/ileum.tsv"))
items = []
for g, lab1, lab2 in [("GSE112366", "评分 0", "评分 > 0"), ("GSE75214", "非活动", "活动")]:
    for contrast, tit in [
        ("low_vs_ref", lab1 + " vs 参照"),
        ("high_vs_ref", lab2 + " vs 参照"),
        ("high_vs_low", lab2 + " vs " + lab1),
    ]:
        z = next(
            x
            for x in ile
            if x["source"] == g and x["contrast"] == contrast and x["program"] == program
        )
        items.append((tit, var(z)))
forest(items, (-2, 30), [0, 10, 20, 30], width=493, step=28)
sub(
    "上三行 GSE112366，按回肠 SES-CD 分组。下三行 GSE75214，沿用来源的活动标签。芯片在各自平台计分。"
)
note(
    "去掉 DUOX2 后，低活动组较参照仍高 5.1 和 12.9 分。把 DUOX2 作为协变量后差异不明确，程序的额外信息量仍需验证。"
)
sub(
    "另一条线索为 ROBO2。明确累及回肠且该处内镜评分为 0 的 21 例，与 26 名对照相比低 0.33 个芯片对数单位。"
)
end(
    "atlas / ileum_states · ileum · duox2_check　　epithelium / clinical_ileal",
    "组间比较不能推出病程先后",
)
start(
    4,
    "跨疾病复核",
    "同一供者的 T 细胞与髓系干扰素程序呈正相关",
    "从系统性红斑狼疮血液项目学习 BM_T_04 和 BM_MonoMac_01。用其他项目的匹配供者检验两个得分是否相关。",
    "1.32fr 1fr",
)
h("A", "移除两组共有的 15 个基因后，每组各保留 15 个基因")
rs = [a for a in read("atlas/robust_pairs.tsv") if a["pair"] == pair]
v = []
for idx, x in enumerate([0, 0.25, 0.5, 0.75, 1]):
    u = 198 + x * 326
    v += [line(u, 2, u, 319, "#dce7eb"), text(u, 338, str(x), 13, "middle", muted)]
for i, a in enumerate(rs):
    y = 19 + i * 35
    scale = lambda x: 198 + 326 * float(x)
    v += [
        text(0, y + 5, cn[a["contrast"]], 14),
        text(152, y + 5, a["n"], 14, "end", muted),
        line(scale(a["min_loo"]), y, scale(a["max_loo"]), y, sky, 6),
        dot(scale(a["exclusive_cor"]), y, 5.3, blue),
        text(575, y + 5, "%.2f" % float(a["exclusive_cor"]), 15, "end"),
    ]
draw(580, 348, v)
sub(
    "左列数字为匹配人数。深色点为控制诊断、项目协变量、两类细胞各自文库量及占比后的偏相关。浅色线为逐人剔除后的范围，并非置信区间。"
)
col()
h("B", "共同变化和病例均值升高是两个问题")
stats([("留出项目", len(rs)), ("供者合计", sum(int(r["n"]) for r in rs)), ("组织分组", "6")])
p(
    "70 对候选组合中，该组合在至少两个组织分组呈同向相关。完整基因集经组内置换校正 q = 0.0105。去掉共有基因并校正细胞占比等因素后，参数检验 q = 0.000019。"
)
note(
    "去掉血液或回肠后，后一项检验的 q 分别升至 0.97 和 0.75。类风湿关节炎项目逐人剔除时，最低相关为 −0.01。"
)
p(
    "尚无充分证据说明相关性在病例中更强。单独检验 53 个程序的病例与参照均值差，也没有一个在两个外部组织通过全局校正。"
)
sub("单细胞汇总信号不能直接证明细胞通信、调控方向或疾病特异性。")
end(
    "atlas / pair_recurrence · robust_pairs · omit_organ · recurrence",
    "按项目拟合，未合并不同项目的原始表达矩阵",
)
start(
    5,
    "银屑病治疗",
    "非病灶皮肤也随治疗变化，参照选择会改变结论",
    "在两项独立于治疗队列的皮肤研究中学习 4 个程序。以含 SERPINB4、PI3 和 IL36G 的 SK1 为例，检查每名患者的配对变化。",
    "1.13fr 1fr",
)
h("A", "第 12 周病灶分别减去本人两种非病灶分数")
obs = defaultdict(dict)
for z in read("skin/scores.tsv"):
    if z["source"] == "201827" and z["arm"] == "Secukinumab" and z["day"] in ["0", "84"]:
        obs[z["person"]][z["site"] + z["day"]] = float(z["SK1"])
diffs = sorted([(d["L84"] - d["N0"], d["L84"] - d["N84"]) for d in obs.values() if len(d) == 4])
assert len(diffs) == 33 and sum(a <= 0 < b for a, b in diffs) == 20
v = []
Y = lambda a: 180 - 4.5 * a
for t0 in range(-30, 31, 10):
    v.extend(
        [
            line(36, Y(t0), 535, Y(t0), muted if t0 == 0 else "#dde6e9"),
            text(27, Y(t0) + 4, t0, 13, "end", muted),
        ]
    )
for i, (a, b) in enumerate(diffs):
    x = i * 15 + 46
    v += [
        line(x, Y(a), x, Y(b), teal if a <= 0 < b else "#c9d7de", 3),
        dot(x, Y(a), 4, vio),
        dot(x, Y(b), 4, orange),
    ]
v.extend(
    [
        dot(48, 14, 5, vio),
        text(60, 19, "减去基线非病灶", 14),
        dot(226, 14, 5, orange),
        text(238, 19, "减去同期非病灶", 14),
        text(525, 19, "SK1 分差", 13, "end", muted),
    ]
)
draw(550, 339, v)
sub(
    "每列一人，按紫点排序。绿色线为 20 名基线参照下差值 ≤ 0、同期参照下差值 > 0 的患者，占 60.6%（供者自助法 95% 区间 45.5% 至 75.8%）。"
)
col()
h("B", "治疗组与安慰剂组的分数变化之差")
items = []
for z in read("skin/controlled.tsv"):
    if z["program"] == "SK1":
        items.append(
            (
                {"dL": "病灶", "dN": "非病灶", "d(L-N)": "两部位之差"}[z["contrast"]],
                var(z, "effect", "low", "high"),
            )
        )
forest(items, (-30, 1), [-30, -20, -10, 0], width=488, step=33)
sub("GSE201827 完整配对，司库奇尤单抗 33 人，安慰剂 22 人。横线为 95% 置信区间。")
h("C", "第 12 周治疗组病灶比参照高多少分？")
table(
    ["参照", "GSE201827", "GSE268958"],
    [
        ["本人基线非病灶", "−6.35", "−0.76"],
        ["本人同期非病灶", "+5.24", "未提供"],
        ["健康皮肤", "+5.51", "+10.67"],
    ],
)
note("另一研究药物不同，缺同期非病灶，无法复核个体翻转比例。")
sub("SK1 为组织表达分数。当前证据不足以预测早期疗效。")
end(
    "skin / scores · controlled · reference · reference_switch",
    "每个队列单独计分，组间差以分数点为单位",
)
print("skin range", np.min(diffs), np.max(diffs))
start(
    6,
    "交互检索",
    "从基因回到程序、分组和原始证据",
    "在 HTML 中输入基因全名，例如 DUOX2 或 IFIT1，也可以直接切换程序。下表保留所有满足覆盖要求的比较，包括阴性结果。",
    "1fr 1.75fr",
)
h("A", "按前 30 个基因检索")
out.append(
    '<div><input id="gene" placeholder="基因符号" aria-label="基因符号"> <select id="sel" aria-label="程序"></select></div><div class="chips" id="source"></div><div id="genes" class="gene"></div><div class="note" id="flag"></div>'
)
sub(
    "IR 仅用正常标注回肠。IM 混合回肠病例与参照。BM 混合血液病例与参照。分数是平均百分位，无诊断阈值。"
)
col()
h("B", "供者层面的病例减参照效应与 95% 置信区间")
out.append('<div id="view"></div>')
sub(
    "人数先列病例、再列参照。q 在发现、外部、同计划留出和活动比较中分别校正。活动比较复用 B 子集病例。外部单项 q 不等于跨组织复现。"
)
end("数据库中可查询 atlas_effects、atlas_eligibility 和 reference_sc_models", "HiMOHub · 研究用途")
data = {}
fx = group(read("atlas/effects.tsv"), "program")
for k, z in programs.items():
    rows = []
    for r in fx[k,]:
        s = dict(external="外部", discovery="发现", same_study_subset="同计划", activity="活动")[
            r["scope"]
        ]
        rows.append(
            [
                cn[r["contrast"]],
                lab[r["reference_class"]],
                s,
                r["n1"] + " / " + r["n0"],
                "%+.2f" % float(r["beta"]),
                "%.2f 至 %.2f" % (float(r["lo"]), float(r["hi"])),
                "%.2g" % float(r["q"]),
            ]
        )
    data[k] = [
        z["top30"].split("|"),
        f"{lineage[z['lineage']]}　训练供者 {z['donors']} 人　秩 {z['ranks']}",
        rows,
        ann[k]["flag"],
    ]
out.append(
    "<script>const result="
    + json.dumps(data, ensure_ascii=False).replace("</", "<\\/")
    + ";"
    + """
const by=id=>document.getElementById(id),sel=by('sel')
function show(){
let item=result[sel.value]
by('genes').textContent=item?item[0].join('  ·  '):'该基因未进入这 53 个程序的前 30 位。'
by('source').textContent=item?item[1]:''
by('flag').textContent=!item?'这不说明基因在原始数据中没有表达。':item[3]?'存在上皮信号混入的可能，需核对亚型和环境 RNA。':'不同项目独立估计。宽置信区间意味着估计不确定，不能直接断言没有差异。'
const t=document.createElement('table')
if(item)[['比较','参照','用途','人数','分差','95% CI','q'],...item[2]].forEach((a,j)=>{let r=t.insertRow();a.forEach((x,i)=>{let c=document.createElement(j?'td':'th');c.textContent=x;if(j&&i===4)c.style.color=Number(x)>0?'#bc4532':'#276d9f';r.append(c)})})
by('view').replaceChildren(t)
}
function select(first){
let val=by('gene').value.trim().toUpperCase()
sel.replaceChildren(...Object.keys(result).filter(k=>!val||result[k][0].includes(val)).map(k=>new Option(k,k)))
if(first)sel.value=first
show()
}
sel.onchange=show;by('gene').oninput=()=>select();select('IR_Epithelial_05')
</script></body></html>"""
)
Path("report/program_transfer.html").write_text("".join(out))
