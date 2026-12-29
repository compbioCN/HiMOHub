"""Build an offline, filterable Chinese review workbook; never re-fit statistics."""

import csv, gzip, math, re, os, json, sys
from pathlib import Path
from collections import Counter
from openpyxl import Workbook, load_workbook
from openpyxl.styles import Alignment, PatternFill, Font
from openpyxl.utils import get_column_letter as col
from openpyxl.formatting.rule import FormulaRule
from openpyxl.worksheet.dimensions import ColumnDimension

base = Path(__file__).resolve().parents[1]
os.chdir(base)
target = Path("report/cohort_inventory.xlsx")
target.parent.mkdir(exist_ok=True)


def read(f):
    with (gzip.open if f.endswith(".gz") else open)(f, "rt", newline="") as h:
        return list(csv.DictReader(h, delimiter="\t"))


sheets = []


def sheet(title, path, note, cols="", rows=None):
    if rows is None:
        rows = read(path)
    assert rows, (title, path)
    keys = cols.split() if cols else list(rows[0])
    assert all(k in rows[0] for k in keys), (title, set(keys) - rows[0].keys())
    sheets.append((title, path, note, keys, rows))


# Significance-independent row inclusion. Full rows retained unless explicitly marked.
sheet(
    "来源覆盖",
    "inventory/sources.tsv",
    "按来源区分登记、有文件、结构可读、质控与实际建模。相同材料可能出现在不同数据库。",
)
sheet(
    "疾病覆盖",
    "inventory/diseases.tsv",
    "登记标签和实际入模归属分开。CLE 为补充标签，不把补充标签算作新增主病种。",
)
sheet(
    "项目分层",
    "inventory/projects.tsv",
    "每行一个项目。level 标出可用层次，reason 列出限制。program_transfer_primary 仅指前一阶段主比较。",
    "project source scope level block registered modeled descriptive program_transfer_primary n_files n_structural n_h5ad n_mtx n_libraries n_models n_desc model_obs supplemental_obs reason title doi url",
)
sheet(
    "单细胞任务",
    "inventory/jobs.tsv",
    "同一材料可有多项任务。先查已计入来源，再使用 allocated。细胞数与人数不能混用。",
    "job project block disease_id suspension tissue role case_units control_units case_obs control_obs observations allocated already_counted_in adjust case_label definition",
)
sheet(
    "矩阵来源",
    "matrix/sources.tsv",
    "按 dataset 回查上游矩阵。profiles 指汇总表达行，cells 为支持细胞或细胞核计数。不同任务可能重复。",
    "dataset contrast layer project disease_id tissue diagnosis selection adjust mode profiles symbols cells description_only path",
)
sheet(
    "亚群分层",
    "matrix/strata.tsv",
    "可按 parent 和 label 核对亚群。subjects 仅在本层次计数，大类和亚群有重叠，不能直接合计。",
)
sheet(
    "分层训练筛选",
    "modules/status.tsv",
    "谱系、大类及亚群的可训练性。reason 为未通过或暂缓的原因，components 仅统计本地成分。",
)
sheet(
    "局部表达成分",
    "modules/local.tsv.gz",
    "每行一个研究内成分。按 dataset、label 和 component 检索。genes 为有序基因表，权重见原文件。",
    "dataset component lineage level label group_name n ranks min_seed median_sub cos genes",
)
sheet(
    "跨来源模块",
    "atlas/programs.tsv",
    "按 stable 筛选删来源后仍稳定的模块。blocks 是来源块数，datasets 可含同一来源的不同亚群。previous 为相近程序。",
)
sheet(
    "模块来源",
    "atlas/members.tsv",
    "将模块连接到局部成分。来源块、细胞层级和细分标签可追溯到单个训练来源。",
)
sheet(
    "模块基因",
    "atlas/weights.tsv",
    "可按基因符号筛选所有候选模块。排序和投票数不能代替基因单独检验。",
)
sheet(
    "删来源检查",
    "atlas/drop_source.tsv",
    "逐一删除来源块后的稳定性。recovery 和 retained 是模块重建指标。",
)
sheet(
    "单细胞比较",
    "atlas/effects.tsv",
    "全部可估计结果。scope 标记训练来源与外部来源。不同层级可能复用供者。q_all 与 q_layer 的校正范围不同。",
    "program dataset source_block project disease_id tissue lineage level label scope n1 n0 mapped detected adjust beta lo hi p q_all q_layer conditional q_conditional",
)
sheet(
    "多组学概览",
    "multi/summary.tsv",
    "按程序查看其他组学的可测范围。支持成员数不代表同一患者有多组学测量。",
)
sheet("多组学模型", "multi/models.tsv", "按 model 定位组织、疾病、测量平台、分析单位及适用范围。")
sheet(
    "空间表达",
    "multi/spatial_effects.tsv",
    "每行一项空间比较。关注 unit、实际患者数及配对的 p_exact。切片内点位不能代替供者。",
    "program model project disease_id contrast unit n1 n0 method adjusted beta lo hi p p_exact q_all family",
)
sheet(
    "部分蛋白面板",
    "multi/projection.tsv",
    "仅保留可作部分面板检验的蛋白结果。按 model 回查来源。测得部分成员不代表整个程序有蛋白验证。",
    "model program n_mapped n_panel eligible n_gene_q05 strongest3 pc3_partial partial_q_all family",
    rows=[
        r
        for r in read("multi/projection.tsv")
        if r["layer"] == "protein" and r["partial_q_all"] != ""
    ],
)
sheet(
    "血清蛋白",
    "multi/ra_olink.tsv",
    "类风湿关节炎血清 Olink 面板。核对覆盖基因数、NPX 与逐基因剔除后的方向。",
)
sheet(
    "遗传证据",
    "multi/genetic_programs.tsv",
    "区分实际检验的成员数、严格共定位及独立位点。数据库收录不等于疾病因果。",
)
sheet(
    "遗传富集",
    "multi/genetic_enrichment.tsv",
    "以对应可检验背景评估富集。单个成员共定位与整个程序富集为不同检验。",
)
sheet(
    "配对设计",
    "therapy/mp_models.tsv",
    "role 区分治疗、安慰剂、组织参考。programs 列是本轮新模块可测数。多访视、多谱系不增加独立人数。",
    "model project contrast disease_id tissue lineage drug visit role n n0 unit site block programs reference_models pair_basis ambiguity",
)
sheet(
    "随访参照",
    "therapy/series.tsv",
    "同一队列内可用的参照以及完整取样条件。L 为病灶或患病组织，N 为自身非病灶，H 随队列定义。",
)
q = {
    (r["family"], r["model"], r["program"], r["contrast"], r["response"]): r
    for r in read("therapy/both_panels.tsv")
}


def clinic(title, tag, stem, note, keys, two=True, selector=None):
    paths = (
        ["therapy/" + stem + ".tsv", "therapy/mp_" + stem + ".tsv"]
        if two
        else ["therapy/mp_" + stem + ".tsv"]
    )
    rows = []
    for path in paths:
        for r in read(path):
            if selector and not selector(r):
                continue
            key = (
                tag,
                r.get("series", r.get("model", "")),
                r["program"],
                r.get("contrast", r.get("criterion", "")),
                r.get("response", ""),
            )
            assert key in q, key
            rows.append(dict(r, all120_q=q[key]["all120_q"], all120_perm_q=q[key]["all120_perm_q"]))
    sheet(title, " + ".join(paths) + " + therapy/both_panels.tsv", note, keys, rows)


clinic(
    "新模块配对变化",
    "paired_or_tissue",
    "effects",
    "仅新模块，保留主动治疗与安慰剂两臂的全部可测配对。效应为各臂末次减基线。",
    "model program disease_id project drug visit role n1 mean0 mean1 effect lo hi p all120_q sign_p",
    False,
    lambda r: r["role"] != "reference",
)
clinic(
    "安慰剂校正",
    "controlled",
    "controlled",
    "两个程序面板全部纳入。主动组变化减安慰剂组变化。all120_q 和 all120_perm_q 分别给出 Welch 与置换校正。",
    "program model placebo_model project drug n_active n_placebo active_delta placebo_delta effect lo hi p all120_q perm_p all120_perm_q",
)
clinic(
    "参照改变",
    "switch",
    "controlled_switch",
    "银屑病第 12 周完整配对。Lt 表示随访病灶，N0 和 Nt 分别表示基线、同期非病灶。两条切换判据分开。",
    "program day criterion tx_yes tx_all placebo_yes placebo_all difference p all120_q",
)
clinic(
    "重点参照差",
    "reference",
    "recovery",
    "按预选的上皮及皮肤程序查看各时点与可用参照。包括阴性比较。全量见原始 recovery 表。",
    "program series project disease_id drug visit reference contrast n n_ref effect lo hi p all120_q",
    selector=lambda r: r["program"]
    in {"SK1", "IR_Epithelial_05", "IM_Epithelial_04", "MP_Epithelial_01"},
)
clinic(
    "肠病应答分层",
    "ibd_response",
    "ibd_response",
    "主动治疗，按来源应答标签分层。response 为 1 时是应答者，0 为未应答者。重复使用同研究参照。",
    "program model response contrast n n_ref effect lo hi p all120_q",
)
clinic(
    "肠病联合检验",
    "joint",
    "ibd_joint",
    "要求两项目均出现基线偏移、随访后仍偏移、期间向参照靠拢。complete=0 不作方向解释。placebo_q 仅按面板内校正。",
    "program complete baseline_sign p all120_q placebo_p placebo_q",
)
clinic(
    "滑膜跨项目",
    "ra_repeat",
    "ra_repeated",
    "至少两个来源同向的组内变化。不同项目缺少相同健康参照，不能判断是否已恢复至健康范围。",
    "program direction p all120_q",
)
sheet(
    "滑膜基线调整",
    "therapy/mp_ra_baseline.tsv",
    "新模块基线应答分层的敏感性分析，额外调整基线 DAS28 和文库量。非个体预测。",
)
sheet(
    "逐项目覆盖",
    "atlas/coverage.tsv",
    "has_cell 为 1 表示有逐细胞表达面板。study_profiles 和 study_allocated 分别为未扣重和扣除已知复用后的观测。",
)
sheet(
    "技术分片转移",
    "atlas/transfer.tsv",
    "新增层含已有项目，不与上游分析细胞数相加。cells 为保留的条码合计。",
)
sheet(
    "逐细胞索引",
    "cells/shards.tsv",
    "30 个逐细胞和单核文件。non_reused 按源文件行号去重，eligible_states 另要求供者质控和分群适用。",
)
sheet(
    "细胞大类校准",
    "classify/calibration.tsv",
    "按来源留出。precision、recall 为阈值选择时的估计。enabled 为 0 不作标签转移。",
)
sheet(
    "重分群",
    "states/states.tsv",
    "分群依据 1,509 个面板基因。各大类单独编号，stable 来源于重复抽取后的一致性。",
)
sheet(
    "亚群标记",
    "states/markers.tsv",
    "每个状态排名靠前的 15 个基因。残差对比、均值与检出率由训练样本计算。",
)
sheet(
    "二级模块",
    "states/subprograms.tsv",
    "在新分群内部重新拟合。n_blocks 是独立计票的来源组，nearest 为上层模块中重叠最多的一项。",
)
sheet(
    "二级模块比较",
    "states/subeffects.tsv",
    "按供者汇总后在具体分群内部比较。outside_training 表示来源组未用于该二级模块的提取。",
)
sheet("亚群比例", "states/proportions.tsv", "在所属大类中的细胞占比差，单位为百分点。")
sheet("亚群内表达", "states/rates.tsv", "各细胞状态内的模块 log2(1+CPM) 差异及 95% 区间。")
sheet(
    "构成与表达分解",
    "states/decomposition.tsv",
    "每万 UMI 的供者等权组均值差。mixture 为各亚群 UMI 权重变化，within 为亚群内表达变化。",
)
sheet(
    "排除模块基因",
    "omitted/decomposition.tsv",
    "先从分群特征剔除 81 个模块基因，再重新分群及分解。",
)
sheet(
    "上皮阳性比例",
    "states/epithelial.tsv",
    "直接检测 S100A8、S100A9、LCN2，不依赖分群。敏感性分析额外控制每位供者的测序深度。",
)
# Keep literal text identifiers (including leading zeros), format scientific notation for P and q.
idcols = set(
    "disease_id project project_id source registered modeled descriptive file_id id step dataset column block cohort program component model sample patient subject response series block_id unit gene gene_id group_name label cell tissue disease scope group family site visit trait term feature contrast lineage chromosome source_block tissue_code job".split()
)
num = re.compile(r"^[+-]?(?:0|[1-9][0-9]*)(?:\.[0-9]+)?(?:[Ee][+-]?\d+)?$")


def convert(k, x):
    if x == "":
        return None
    if k in idcols and k not in ["registered", "modeled", "descriptive"] or k.endswith("_id"):
        return x
    if k in ["registered", "modeled", "descriptive"] and "." in x:
        return x
    if len(x) < 28 and num.fullmatch(x):
        if x.lstrip("+-").isdigit():
            if len(x) < 15:
                return int(x)
        elif math.isfinite(float(x)):
            return float(x)
    return x


def pvalue(k):
    return (
        k
        in [
            "p",
            "q",
            "sign_p",
            "raw_q",
            "all120_q",
            "all120_perm_q",
            "p_exact",
            "perm_p",
            "placebo_p",
            "placebo_q",
        ]
        or k.startswith("q_")
        or k.endswith("_q_all")
    )


def fill(hex):
    return PatternFill("solid", fgColor=hex)


DARK = "15374C"
WHITE = "FFFFFF"
TEAL = "376E69"
BLUE = "276D9F"
BG = "EFF5F8"
dark = fill(DARK)
pale = fill(BG)
hi = fill("DDF3E9")
font = Font(name="Calibri", size=10, color=DARK)
heading = Font(name="Calibri", size=11, bold=True, color=WHITE)
link = Font(name="Calibri", size=11, bold=True, color=BLUE, underline="single")
center = Alignment(vertical="center", horizontal="center")
left = Alignment(vertical="center", horizontal="left")
wrap = Alignment(vertical="center", wrap_text=True)
wb = Workbook()
nav = wb.active
nav.title = "审阅目录"
nav.sheet_view.showGridLines = False


def banner(ws, row, n, txt, color=DARK, height=26):
    ws.merge_cells(start_row=row, start_column=1, end_row=row, end_column=n)
    c = ws.cell(row, 1, txt)
    c.font = heading
    c.fill = fill(color)
    c.alignment = wrap
    ws.row_dimensions[row].height = height


pages = []
allrows = 0
for i, (title, path, note, h, rr) in enumerate(sheets, 1):
    cat = 0 if i <= 4 else 1 if i <= 13 else 2 if i <= 20 else 3
    color = ["276D9F", "726BAE", "397E74", "A74E38"][cat]
    ws = wb.create_sheet(title)
    ws.sheet_properties.pageSetUpPr.fitToPage = True
    ws.sheet_properties.tabColor = color
    ws.sheet_view.showGridLines = False
    ws.sheet_view.zoomScale = 85
    ws.freeze_panes = "C5"
    ws["A1"] = "返回目录"
    ws["A1"].hyperlink = "#'审阅目录'!A" + str(i + 5)
    ws["A1"].font = link
    ws.merge_cells(start_row=1, start_column=2, end_row=1, end_column=len(h))
    ws["B1"] = f"  {i:02d}    {title}     /     {len(rr):,} 行"
    ws["B1"].font = heading
    ws["B1"].fill = fill(color)
    ws["B1"].alignment = left
    ws.row_dimensions[1].height = 25
    ws.merge_cells(start_row=2, start_column=1, end_row=2, end_column=len(h))
    ws["A2"] = note
    ws["A2"].font = font
    ws["A2"].alignment = wrap
    ws["A2"].fill = pale
    ws.row_dimensions[2].height = 32
    ws.merge_cells(start_row=3, start_column=1, end_row=3, end_column=len(h))
    ws["A3"] = path
    ws["A3"].font = Font(name="Calibri", color="657D8A", italic=True, size=10)
    ws.row_dimensions[4].height = 23
    for j, k in enumerate(h, 1):
        c = ws.cell(4, j, k)
        c.fill = dark
        c.font = heading
        c.alignment = left
        w = max(
            14,
            len(k) + 4,
            max((len(x[k]) for x in rr[:90] if not num.fullmatch(x[k])), default=0) + 2,
        )
        ws.column_dimensions[col(j)].width = min(60, max(w, 19 if j == 1 else 15))
        if pvalue(k) and "q" in k:
            ws.conditional_formatting.add(
                f"{col(j)}5:{col(j)}{len(rr) + 4}",
                FormulaRule(formula=[f"AND(ISNUMBER({col(j)}5),{col(j)}5<0.05)"], fill=hi),
            )
    for row, z in enumerate(rr, 5):
        for j, k in enumerate(h, 1):
            v = convert(k, z[k])
            if v is None:
                continue
            c = ws.cell(row, j, v)
            if isinstance(v, str):
                assert len(v) < 32768
                c.data_type = "s"
            elif isinstance(v, float):
                c.number_format = "0.00E+00" if pvalue(k) else "0.0000"
            if row % 2 == 0:
                c.fill = pale
    ws.auto_filter.ref = "A4:" + col(len(h)) + str(4 + len(rr))
    pages.append((title, len(rr), h, path, note, color))
    allrows += len(rr)
    print(i, title, len(rr), flush=True)
nav.freeze_panes = "B6"
for j, w in enumerate([24, 10, 74, 45], 1):
    nav.column_dimensions[col(j)].width = w
banner(nav, 1, 4, "   HiMOHub    /    第七步    ·    单细胞亚群、跨来源程序及纵向参照", DARK, 34)
banner(
    nav,
    2,
    4,
    "   点击表名进入，点击每页左上角返回。支持按病种编码、项目或程序筛选。不同层级、访视和亚群会复用同一供者。",
    BLUE,
    26,
)
for r, msg in [
    (
        3,
        "按工作表和原文件对应审阅。保留英文表头便于回查。空白表示未记录、未检测或不适用。q 值及其校正范围见各模块说明。",
    ),
    (
        4,
        "部分工作表只保留关键列。重点参照差为按基因集选取的示例，未按显著性筛选。疾病编码保留前导零。不同表的行数不得相加估算独立队列。",
    ),
]:
    nav.merge_cells(start_row=r, start_column=1, end_row=r, end_column=4)
    c = nav.cell(r, 1, msg)
    c.font = font
    c.fill = pale
    c.alignment = wrap
    nav.row_dimensions[r].height = 29
for j, k in enumerate(["工作表", "行数", "用途和限制", "数据来源"], 1):
    c = nav.cell(5, j, k)
    c.font = heading
    c.fill = dark
    c.alignment = left
nav.row_dimensions[5].height = 24
for j, (title, n, h, path, note, color) in enumerate(pages, 6):
    nav.row_dimensions[j].height = 50
    for i, v in enumerate([title, n, note, path], 1):
        c = nav.cell(j, i, v)
        c.font = font
        c.alignment = wrap
        if j % 2 == 0:
            c.fill = pale
        if i == 1:
            c.hyperlink = "#'" + title + "'!A1"
            c.font = Font(name="Calibri", size=11, color=color, bold=True, underline="single")
tmp = target.with_name(".cohort_inventory_check.xlsx")
wb.save(tmp)
print("saved", tmp, flush=True)
t = load_workbook(tmp, read_only=True, data_only=False)
assert t.sheetnames == ["审阅目录"] + [a[0] for a in pages]
for i, (title, n, h, path, note, color) in enumerate(pages, 1):
    ws = t[title]
    assert ws.max_row == n + 4 and ws.max_column == len(h)
    got = next(ws.iter_rows(min_row=4, max_row=4, values_only=True))
    assert list(got) == h
    assert t["审阅目录"].cell(i + 5, 1).value == title and t["审阅目录"].cell(i + 5, 2).value == n
    if "disease_id" in h:
        a = ws.cell(5, 1 + h.index("disease_id")).value
        assert a is None or isinstance(a, str)
t.close()
os.replace(tmp, target)
print("PASS", len(pages) + 1, "tabs", allrows, "data rows", target.stat().st_size, "bytes")
