"""Render selected full test families and verify Excel values against the immutable release."""

import csv, math, sqlite3, re, hashlib, os
from pathlib import Path
from openpyxl import Workbook, load_workbook
from openpyxl.styles import Font, Alignment, PatternFill
from openpyxl.utils import get_column_letter as col
from openpyxl.worksheet.hyperlink import Hyperlink
from openpyxl.formatting.rule import FormulaRule

base = Path(__file__).resolve().parents[1]
db = sqlite3.connect((base / "bulk_contrasts.sqlite").as_uri() + "?mode=ro&immutable=1", uri=True)
db.execute("pragma query_only=on")
out = base / "report/bulk_contrasts.xlsx"
with (base / "report/catalog.tsv").open() as f:
    cat = {
        r["table_name"]: (r["file"], int(r["rows"]), r["sha256"])
        for r in csv.DictReader(f, delimiter="\t")
    }
assert cat == {k: (f, int(n), h) for k, f, n, h in db.execute("select * from catalog")}
palette = re.findall("#([A-F0-9]{6})", (base / "../HiMOHub_palette.R").read_text())[:16]
W = Workbook()
G = W.active
G.title = "导览"
pages = {}
used = set()


def add(title, tag, i, n, desc, note, fields, names, sql):
    sql = "SELECT " + fields + " FROM " + sql
    cur = db.execute(sql)
    keys = [t[0] for t in cur.description]
    rows = cur.fetchall()
    labels = names.split()
    assert len(labels) == len(keys) and len(rows) == n, (title, len(rows), len(keys), len(labels))
    sources = [k for k in cat if re.search(r"\b" + k + r"\b", sql)]
    used.update(sources)
    pages[title] = (tag, palette[i], desc, note, keys, labels, rows, sources)


add(
    "候选基因",
    "总览",
    7,
    115,
    "从基因进入细胞、蛋白、空间与遗传结果",
    "104 个组织候选和 12 个肾脏候选共用 SOD2。计数列按检验记录汇总，源表的 eQTL 校正范围沿用发表值。",
    "b.gene,b.focus,c.expected_bulk,c.expected_kidney,c.tested_models,b.cell_site_bh,b.confirmed_with_two_ileal_cohorts,b.protein_family_q05,b.spatial_family_q05,b.tested_protein,b.tested_spatial,b.kidney_joint_q,g.base_test,g.base_q05,g.interaction_test,g.interaction_q05,g.coloc_test,g.pp80,g.strict_support,g.h4_max,g.trait80",
    "基因 预设名单 组织预期方向 肾脏预期方向 细胞模型数 两组织通过的谱系 双回肠与肠外通过 蛋白组内通过 空间组内通过 已测蛋白组合 已测空间组合 肾脏联合q 基础eQTL数 基础达标数 交互eQTL数 交互达标数 共定位数 H4≥0.8数 严格支持数 最大H4 对应性状",
    "bridge_index b join cells_candidate_index c using(gene) join genetic_panel g using(gene) order by b.gene",
)
add(
    "跨病共享",
    "01 共享",
    0,
    96,
    "不同疾病出现的同向变化能否跨组织重复",
    "排除口腔。all 保留其余组织，其余行依次去除一类。q3 检验至少三病同向，q 要求三类组织各至少两病同向。全体 8 项与剔除后 88 项分开 BH。",
    "a.program,zh,exclude,n_disease,families2,dir3,q3,direction,q,p3,p,symbols",
    "程序 中文名 剔除组织 可比病种数 至少两病的组织类 三病方向 三病q 三类方向 三类q 三病P 三类P 程序成员",
    "atlas_shared a join scripts_programs using(program) order by exclude!='all',exclude,q3",
)
add(
    "疾病与连续轴",
    "共享与结构",
    0,
    678,
    "按疾病、取材与程序或连续轴查看效应",
    "程序 453 项与连续轴 225 项分开，均值与同向复现分别 BH。both 还要求方向一致且删一不翻转。axis 为连续分数，权重见 atlas/axes.tsv。",
    "disease,a.compartment,zh,a.design,a.program,k,effect,lo,hi,q,rep_q,both,I2,no_flip,p,rep_p,n1,n0,indices,a.disease_id",
    "疾病 组织 中文名 比较设计 程序或轴 来源数 标准化效应 下限 上限 均值q 复现q 双检验稳健 异质性百分比 删一不翻转 均值P 复现P 组1用量 组0用量 来源索引 病种ID",
    'atlas_meta a join atlas_disease using(disease_id) join scripts_programs using(program) union all select disease,site,"连续轴",design,axis,k,effect,lo,hi,q,rep_q,null,I2,null,p,rep_p,null,null,indices,disease_id from atlas_axis_meta join atlas_disease using(disease_id) order by 12 desc,9',
)
add(
    "组织差异",
    "02 组织",
    4,
    342,
    "同一疾病的两类组织是否呈现不同效应",
    "效应差为组织 1 减组织 0。剔除两边复用来源，342 项统一 BH。不同组织的取材和人群也可能不同。",
    "disease,zh,tissue1,tissue0,effect,lo,hi,q,p,b1,b0,k1,k0,excluded_shared,indices1,indices0,design,program,disease_id",
    "疾病 程序名称 组织1 组织0 效应差 下限 上限 组织差异q 原始P 组织1效应 组织0效应 来源数1 来源数0 剔除复用数 来源索引1 来源索引0 设计 程序 病种ID",
    "atlas_tissue join atlas_disease using(disease_id) join scripts_programs using(program) order by q",
)
add(
    "唾液与皮肤专题",
    "专题",
    8,
    153,
    "牙周炎与牙龈炎有何差异，银屑病皮损与全血是否同步",
    "两个专题独立分析。唾液 SRM 为病例减牙龈炎，99 项 BH。银屑病为同人皮损变化减全血变化，54 项 BH。combined 重用两组患者。",
    """"牙周炎" as disease,gene,feature,"case",reference,effect,lo,hi,q,p,n1,n0,project,"SRM" as unit,null as week,null as skin,null as blood""",
    "疾病 基因或程序 原始特征 病例或治疗组 参照 效应 下限 上限 专题内q 原始P 病例或配对数 参照人数 原项目 单位 周次 皮损变化 全血变化",
    "bridge_saliva_specificity union all select '银屑病',program,null,[group],'全血',effect,lo,hi,q,p,n,n,'ArrayExpress/E-MTAB-14509','百分位点',week,skin,blood from atlas_paired_tissue order by 1,9",
)
add(
    "图谱来源",
    "01–03",
    8,
    654,
    "把汇总结果还原到原项目和比较设计",
    "用 indices 中的单个值筛选 idx。组 1 相对组 0。相同来源块可能复用样本，不能累加为独立患者数。此表同时保留未进入汇总的模型。",
    "idx,disease,project,group1,group0,n1,n0,unit,tissue,design,compartment,assay,platform,contrast,covariates,origin,source_id,block,disease_id",
    "来源索引 疾病 原项目 组1 组0 用量1 用量0 分析单位 原组织 设计 归并组织 技术 平台 比较编号 协变量 源库 原ID 复用块 病种ID",
    "atlas_contrasts",
)
add(
    "细胞复现",
    "04 细胞",
    3,
    610,
    "两项克罗恩病回肠研究与肠外组织是否同向",
    "重点基因子集。全部 58,890 个基因与谱系组合上分别计算 BH 和 Holm。效应为供者伪汇总 log₂ 差。三个模型编号可在细胞程序表回查。",
    "gene,lineage,direction,q,holm,other_site,other_contrast,effect1,effect2,effect_other,p,p_ileum,p_other,ileum1,ileum2,other_model,n_other_sites,n_other_projects,focus",
    "基因 谱系 方向 联合q Holm调整 肠外组织 肠外比较 回肠效应1 回肠效应2 肠外效应 联合P 回肠P 肠外P 回肠模型1 回肠模型2 肠外模型 肠外组织数 肠外项目数 预设名单",
    "cells_gut_plus_focus order by q",
)
add(
    "细胞程序",
    "04 细胞",
    3,
    624,
    "供者表达差异与细胞比例变化是否并存",
    "原模型与加入同人细胞比例的模型分别 BH。比例差按百分点计，按 78 个模型单独校正，每个程序行重复显示。同一供者可贡献多个谱系。",
    "a.id,disease,a.lineage,zh,a.feature,a.status,a.effect,a.lo,a.hi,a.q,a.conditional_effect,a.conditional_q,b.matched_effect,b.matched_q,a.loo_donor,a.loo_gene,a.n1,a.n0,a.project,a.contrast,a.tissue,a.disease_id,a.p",
    "模型ID 疾病 谱系 程序名称 程序 可估状态 表达效应 下限 上限 表达q 调比例效应 调比例q 比例差百分点 比例差q 删供者保向 删成员保向 组1人数 组0人数 原项目 原比较 组织 病种ID 原始P",
    "cells_donor_programs a join cells_composition b on a.id=b.id join atlas_disease d on d.disease_id=a.disease_id join scripts_programs on program=a.feature order by a.id,a.feature",
)
add(
    "干预与参考",
    "05 治疗",
    12,
    774,
    "干预后变化与病灶方向相反吗",
    "active 与 placebo 为治疗后减前，参考为病灶或病例减对照。单位为表达排名百分点。各角色按计划模型数 × 9 分开 BH。安慰剂差值为两组变化之差，99 项另校正。",
    "a.model,disease,a.role,a.drug,a.visit,a.program,a.effect,a.lo,a.hi,a.q,a.opposite_hit,a.loo,a.n,a.n0,a.tissue,a.lineage,a.project,a.site,a.ref_up,a.ref_down,a.candidate_source_overlap,a.block,a.disease_id,a.p,b.control_model,b.n as n_treated,b.n_placebo,b.effect as difference,b.q as welch_q,b.perm_q",
    "模型ID 疾病 角色 药物 随访 程序 效应 下限 上限 角色内q 显著且反向 删一保向 配对或组1数 基线或组0数 组织 谱系 原项目 疾病组织 参考上调 参考下调 重用候选来源 复用块 病种ID 原始P 安慰剂模型 可比治疗数 安慰剂数 两组变化差 组间q 置换q",
    "therapy_programs a join atlas_disease d on d.disease_id=a.disease_id left join therapy_controlled b on a.model=b.model and a.program=b.feature and b.type='program' order by a.role,a.q",
)
add(
    "干预复现",
    "05 治疗",
    12,
    452,
    "病灶与治疗的反向信号经得起更换项目吗",
    "要求两参考项目同向且至少两治疗项目反向。36 项程序与 416 项基因分开 BH。最弱 q 取逐一删除治疗项目的最不利结果复算。模型编号回查干预与参考。",
    "site,type,feature,ref_dir,q,worst_loo_q,rank_q,alt_q,rank_alt_pass,p,reference,active,active_nominal,alt_active,ref_count,active_count",
    "疾病组织 类别 基因或程序 参考方向 联合q 最弱q 排名法q 换臂q 两种复算均过 联合P 参考模型 治疗模型 名义反向模型 更换治疗臂 参考数 治疗数",
    "therapy_replication order by type desc,q",
)
add(
    "遗传对照",
    "遗传",
    6,
    544,
    "同病种是否同时出现表达和遗传信号",
    "窗口 P < 5×10⁻⁸ 只提示附近有关联。H4 为共定位后验概率。严格支持还需满足遗传学门槛，见 genetic/README.md。同一位点可能对应多个基因。",
    "gene,disease,trait,expression_call,rescan_windows,positive_windows,non_MHC_positive,min_GWAS_p,best_project,coloc_tests,max_h4,pp80,strict_support,best_context,shared_variant,disease_id",
    "基因 疾病 性状 表达结论 重扫窗口 达标窗口 非MHC达标 最低GWAS值 对应项目 共定位检验 最大H4 H4≥0.8数 严格支持数 对应环境 共享变异 病种ID",
    "genetic_matched_trait join atlas_disease using(disease_id) order by max_h4 desc,gene",
)
add(
    "跨组学核对",
    "多组学",
    7,
    db.execute(
        "select count(*) from (select * from bridge_focus union select * from bridge_hits)"
    ).fetchone()[0],
    "细胞与蛋白或空间信号是否同向",
    "保留重点组合及所有组内通过项。同向取最大双侧 P，异向取 1。13 组分别 BH，另对 211,911 项全局 BH。各列按竖线顺序对应，单位见模型表。",
    "gene,lineage,family,direction,q,q_all,p,focus,models,effects,features,p_raw,q_raw",
    "基因 谱系 组合 方向 组内q 全局q 联合P 预设名单 模型ID 原效应序列 原特征ID 原始P序列 局部q序列",
    "(select * from bridge_focus union select * from bridge_hits) order by q_all,q",
)
add(
    "跨组学模型",
    "多组学",
    7,
    90,
    "查项目编号、测量尺度与分析单位",
    "P 前缀对应 study_harmonization 的 comparison.id，S 前缀对应 assay_comparisons/report/models.tsv。组间共享样本，跨队列同向不能证明蛋白的分泌来源。",
    "key,disease,project,tissue,lineage,modality,scale,unit,n1,n0,contrast,notes,n_unique,disease_id",
    "模型ID 疾病 原项目 组织 谱系 组学 量纲 分析单位 组1用量 组0用量 原比较 备注 唯一映射数 病种ID",
    "bridge_models join atlas_disease using(disease_id) order by key",
)
print([(t, len(z[6])) for t, z in pages.items()])
for k in used:
    path, n, digest = cat[k]
    assert db.execute(f'select count(*) from "{k}"').fetchone()[0] == n
    with (base / path).open("rb") as stream:
        assert hashlib.file_digest(stream, "sha256").hexdigest() == digest, path
db.close()
ink = "173554"
blue = "276D9F"
white = "FFFFFF"
ice = "F0F6FA"
mint = "E2F4EC"


def fill(c):
    return PatternFill("solid", fgColor="FF" + c)


def font(sz=10, c=ink, b=False):
    return Font(name="Microsoft YaHei", size=sz, bold=b, color="FF" + c)


def align(h):
    return Alignment(horizontal=h, vertical="center", wrap_text=True)


def label(ws, r, a, b, txt, bg=white, fg=ink, size=10, bold=False, link=None, center=False):
    if b > a:
        ws.merge_cells(start_row=r, end_row=r, start_column=a, end_column=b)
    c = ws.cell(r, a, txt)
    c.font = font(size, fg, bold)
    c.fill = fill(bg)
    c.alignment = align("center" if center else "left")
    if link:
        c.hyperlink = Hyperlink(ref=c.coordinate, location="'" + link + "'!A1", display=txt)


def init(ws, color):
    ws.sheet_view.showGridLines = False
    ws.sheet_view.zoomScale = 85
    ws.sheet_properties.pageSetUpPr.fitToPage = True
    ws.page_setup.orientation = "landscape"
    ws.page_setup.paperSize = ws.PAPERSIZE_A3
    ws.page_setup.fitToWidth = 1
    ws.page_setup.fitToHeight = 0
    ws.sheet_properties.tabColor = color
    ws.sheet_format.defaultRowHeight = 25


init(G, blue)
for j, w in enumerate([14, 21, 51, 11, 65], 1):
    G.column_dimensions[col(j)].width = w
label(
    G,
    1,
    1,
    5,
    "   HiMOHub    /    人类炎症多组学图谱      ·      第五步研究工作簿",
    ink,
    white,
    17,
    True,
)
G.row_dimensions[1].height = 42
label(
    G,
    2,
    1,
    5,
    "   2026.12.18     公开数据再分析     /     单击表名打开结果。用筛选器按病种、基因或程序查找。双行表头保留字段名。",
    ice,
    ink,
    11,
)
for j, h in enumerate(
    ["方向", "进入工作表 ↗", "研究问题", "行数", "本地源文件   /   SQL 表名见各页第 3 行"], 1
):
    label(G, 3, j, j, h, blue, white, 10, True, center=True)
G.freeze_panes = "A4"
qfields = set(
    "q q3 rep_q conditional_q matched_q welch_q perm_q worst_loo_q rank_q alt_q q_all holm kidney_joint_q".split()
)
prob = qfields | set("p p3 rep_p p_ileum p_other min_GWAS_p".split())


def light(color):
    return "".join(
        f"{round(int(color[i : i + 2], 16) * 0.18 + 255 * 0.82):02X}" for i in range(0, 6, 2)
    )


rowfill = [fill(white), fill(ice)]
fonts = [font(), font(10, blue, True)]
aligns = {s: align(s) for s in ["left", "right", "center"]}
for ix, (title, (tag, color, desc, note, keys, names, rows, sources)) in enumerate(
    pages.items(), 4
):
    ws = W.create_sheet(title)
    init(ws, color)
    soft = light(color)
    linebg = white if ix % 2 == 0 else ice
    label(G, ix, 1, 1, tag, soft, ink, 10, True, center=True)
    label(G, ix, 2, 2, title, blue, white, 11, True, title, True)
    label(G, ix, 3, 3, "  " + desc, linebg)
    label(G, ix, 4, 4, len(rows), linebg, ink, 11, True, center=True)
    label(
        G,
        ix,
        5,
        5,
        "  "
        + "   ·   ".join(
            cat[k][0] for k in sources if k not in ("scripts_programs", "atlas_disease")
        ),
        linebg,
        ink,
        9,
    )
    G.row_dimensions[ix].height = 34
    last = col(len(keys))
    widths = []
    for j, (key, name) in enumerate(zip(keys, names), 1):

        def length(x):
            return sum(2 if ord(a) > 127 else 1 for a in str(x))

        lengths = [length(row[j - 1]) for row in rows if isinstance(row[j - 1], str)]
        w = min(
            49, max([15, len(key) + 4, length(name) + 4] + [int(x * 0.82) + 3 for x in lengths])
        )
        widths.append(w)
        ws.column_dimensions[col(j)].width = w
        label(
            ws,
            4,
            j,
            j,
            name + "\n" + key,
            blue if key in qfields else ink,
            white,
            9,
            True,
            center=True,
        )
        if key in qfields:
            coord = col(j) + "5"
            ws.conditional_formatting.add(
                f"{coord}:{col(j)}{len(rows) + 4}",
                FormulaRule(
                    formula=[f"AND(ISNUMBER({coord}),{coord}<0.05)"],
                    fill=fill("BDE7DC"),
                    font=font(10, "0D5749", True),
                ),
            )
    end = next((j for j in range(2, len(keys) + 1) if sum(widths[:j]) >= 154), len(keys))
    label(ws, 1, 1, 1, "‹  导览", soft, ink, 11, True, "导览", True)
    label(
        ws,
        1,
        2,
        end,
        "   " + title + "     /     " + desc + "      ·     " + format(len(rows), ",") + " 项",
        ink,
        white,
        13,
        True,
    )
    label(ws, 2, 1, end, "   " + note, soft, ink, 10)
    label(
        ws,
        3,
        1,
        end,
        "   SQLite    /    "
        + "   +   ".join(sources)
        + "      ·     绿色标记调整值 < 0.05，空白表示缺失或不适用。",
        ice,
        ink,
        9,
    )
    for r, h in enumerate([33, 36, 27, 41], 1):
        ws.row_dimensions[r].height = h
    ws.freeze_panes = "C5"
    ws.auto_filter.ref = f"A4:{last}{len(rows) + 4}"
    ws.print_title_rows = "1:4"
    for r, row in enumerate(rows, 5):
        height = 24
        for j, (key, v, w) in enumerate(zip(keys, row, widths), 1):
            if v is None:
                continue
            c = ws.cell(r, j, v)
            if isinstance(v, str):
                c.data_type = "s"
                height = max(height, 16 * math.ceil(length(v) / (w - 3)))
            elif key in prob:
                c.number_format = "[<0.001]0.00E+00;0.0000"
            elif isinstance(v, float):
                c.number_format = "#,##0.000"
            c.alignment = aligns["left" if isinstance(v, str) else "right"]
            c.font = fonts[int(j == 1)]
            c.fill = rowfill[(r - 5) % 2]
        if height > 24:
            ws.row_dimensions[r].height = min(88, height)
for r, (lead, txt) in enumerate(
    [
        (
            "怎样读方向",
            "病例、病灶或干预后相对各自参照组。1 表示正向，−1 表示负向，跨组学的 0 表示方向不一致。效应的上下限为 95% 置信区间。",
        ),
        (
            "怎样读显著性",
            "绿色为所在检验范围的调整值小于 0.05。BH 控制假发现率，Holm 控制家族错误率。H4 为后验概率。筛选或排序不会重新校正。",
        ),
        (
            "如何追溯",
            "图谱索引、细胞模型、治疗模型和跨组学模型各有自己的编号。来源的疾病、组织和项目需共同核对。成对治疗变化不能单独证明药效。",
        ),
        (
            "未达标与未覆盖",
            "可估但未达标的比较仍保留。空白表示缺失、未测、不适用或没有可列出的项目。不同检验可重用同一批人，行数不等于独立样本量。",
        ),
        (
            "示例查询",
            "筛选 STAT1 查看回肠与肠外谱系。筛选 PsO_skin 比较联合 q 和删一项目的最弱 q。筛选 ROBO2 比较跨组学组内和全局校正。",
        ),
        (
            "资料范围",
            "本工作簿为选表，完整结果见 bulk_contrasts.sqlite。源文件路径相对第五步目录。report/catalog.tsv 列出各表行数与 SHA-256。",
        ),
    ],
    17,
):
    label(G, r, 1, 2, "  " + lead, ink, white, 10, True)
    label(G, r, 3, 5, "  " + txt, ice if r % 2 else white)
    G.row_dimensions[r].height = 30
W.properties.creator = "HiMOHub"
W.properties.title = "HiMOHub 第五步研究工作簿"
W.save(out)
R = load_workbook(out, read_only=True)
assert R.sheetnames == ["导览", *pages]
for title, (_, _, _, _, keys, names, rows, _) in pages.items():
    ws = R[title]
    assert (ws.max_row, ws.max_column) == (len(rows) + 4, len(keys))
    assert list(next(ws.iter_rows(min_row=4, max_row=4, values_only=True))) == [
        n + "\n" + k for k, n in zip(keys, names)
    ]
    for expected, got in zip(rows, ws.iter_rows(min_row=5, values_only=True), strict=True):
        for a, b in zip(expected, got, strict=True):
            assert a == b or isinstance(a, float) and math.isclose(a, b, rel_tol=1e-14), (
                title,
                a,
                b,
            )
R.close()
print(
    "Verified source hashes, tables and xlsx values",
    len(used),
    len(W.sheetnames),
    sum(len(z[6]) for z in pages.values()),
    out.stat().st_size,
)
