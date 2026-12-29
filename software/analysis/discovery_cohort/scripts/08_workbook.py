"""Build the aggregate-only HiMOHub workbook from completed discovery tables."""

from pathlib import Path
import csv
import gzip
import json
import math
import os
from collections import Counter, defaultdict
from functools import lru_cache
from statistics import median
from zipfile import ZipFile
from openpyxl import Workbook, load_workbook
from openpyxl.styles import Font, Alignment, PatternFill
from openpyxl.utils import get_column_letter as col
from openpyxl.worksheet.hyperlink import Hyperlink
from openpyxl.worksheet.page import PageMargins

ROOT = Path(__file__).resolve().parents[1]
SOURCE_REGISTRY = (
    Path(os.environ.get("HIMOHUB_SOURCE_REGISTRY") or ROOT.parent / "source_registry").expanduser().resolve()
)
OUT = ROOT / "report" / "HiMOHub_第二阶段分析与质控.xlsx"
BLUE, PURPLE, GREEN, RED, GOLD, LIGHT = ("276D9F", "726BAE", "60A897", "E05F48", "F5BC6E", "8AB6D6")
NAVY, DARK, WHITE, PALE = "183B57", "223F55", "FFFFFF", "F0F6FB"
Q, D, INT, PCT = "0.00E+00", "0.0000", "#,##0", "0.0%"


def read(path):
    path = ROOT / path
    with (gzip.open if path.suffix == ".gz" else open)(
        path, "rt", encoding="utf-8-sig", newline=""
    ) as f:
        yield from csv.DictReader(f, delimiter="\t")


def results(name):
    return list(read("results/" + name + ".tsv"))


def index(rows, key):
    rows = list(rows)
    d = {r[key]: r for r in rows}
    assert len(rows) == len(d)
    return d


def num(x):
    if x in (None, "", "NA", "NaN"):
        return None
    x = float(x)
    assert math.isfinite(x)
    return x


def nums(row, keys):
    return [num(row[k]) for k in keys.split()]


def yn(v):
    return "是" if v else "否"


def accession(v):
    return v.split("/")[-1]


def link_for(project):
    key = accession(project)
    if project.startswith("GEO/"):
        return "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=" + key
    if project.startswith("ArrayExpress/"):
        return "https://www.ebi.ac.uk/biostudies/arrayexpress/studies/" + key
    if project.startswith("ENA/"):
        return "https://www.ebi.ac.uk/ena/browser/view/" + key


def ref(project):
    url = link_for(project)
    return (accession(project), url) if url else accession(project)


def width(s):
    return sum(2 if ord(v) > 255 else 1 for v in s)


@lru_cache(None)
def fill(c):
    return PatternFill("solid", fgColor=c)


@lru_cache(None)
def font(color, bold=False, size=10, link=False):
    return Font(
        name="Microsoft YaHei",
        size=size,
        color=color,
        bold=bold,
        underline="single" if link else None,
    )


@lru_cache(None)
def align(side, wrap=False):
    return Alignment(
        horizontal=side, vertical="center", wrap_text=wrap, indent=1 if side == "left" else 0
    )


def paint(c, value, bg, fg=DARK, bold=False, size=10, side="left", wrap=False):
    target = None
    if isinstance(value, tuple):
        value, target = value
    c.value = value
    if isinstance(value, str):
        c.data_type = "s"
    if target:
        if target.startswith("https://"):
            c.hyperlink = target
        else:
            c.hyperlink = Hyperlink(ref=c.coordinate, location=f"'{target}'!A1", display=value)
    c.fill = fill(bg)
    c.font = font(fg, bold, size, bool(target))
    c.alignment = align(side, wrap)
    return c


def strip(ws, row, start, end, *args, **kwargs):
    if end > start:
        ws.merge_cells(start_row=row, start_column=start, end_row=row, end_column=end)
    return paint(ws.cell(row, start), *args, **kwargs)


wb = Workbook()
home = wb.active
home.title = "首页"
nav = []
CATEGORIES = {
    "数据筛选": BLUE,
    "表达分析": PURPLE,
    "纵向随访": "27786F",
    "质量复核": "985C21",
    "来源与方法": NAVY,
}


def setup(ws, color):
    ws.sheet_view.showGridLines = False
    ws.sheet_view.zoomScale = 90
    ws.sheet_properties.pageSetUpPr.fitToPage = True
    ws.sheet_properties.tabColor = color
    ws.page_setup.orientation = "landscape"
    ws.page_setup.paperSize = ws.PAPERSIZE_A3
    ws.page_setup.fitToHeight = 0
    ws.page_setup.fitToWidth = 1
    ws.page_margins = PageMargins(left=0.25, right=0.25, top=0.42, bottom=0.5)
    ws.oddFooter.left.text = "HiMOHub   /   第二阶段     &A"
    ws.oddFooter.right.text = "&P  /  &N"


def table(category, name, summary, note, specs, data, freeze=1):
    """Column descriptions are label, Excel width and optional number format."""
    ws = wb.create_sheet(name)
    color = CATEGORIES[category]
    setup(ws, color)
    widths, formats = [], []
    for i, s in enumerate(specs.split("|"), 1):
        title, n, *fmt = s.split(":")
        n = int(n)
        widths.append(n)
        formats.append(
            {"n": INT, "d": D, "q": Q, "p": PCT, "w": "0.000000"}.get(fmt[0]) if fmt else None
        )
        ws.column_dimensions[col(i)].width = n
        paint(ws.cell(4, i), title, color, WHITE, True, 10, "center", True)
    stop = next((k for k in range(3, len(widths) + 1) if sum(widths[:k]) >= 128), len(widths))
    paint(ws["A1"], ("返回首页", "首页"), BLUE, WHITE, True, 11, "center")
    strip(
        ws, 1, 2, stop, f"{len(nav) + 1:02d}    {name}     /     {summary}", NAVY, WHITE, True, 13
    )
    strip(ws, 2, 1, stop, note, PALE, NAVY, False, 10, wrap=True)
    ws.row_dimensions[1].height = 33
    ws.row_dimensions[2].height = max(35, 17 * math.ceil(width(note) / (sum(widths[:stop]) * 0.75)))
    ws.row_dimensions[3].height = 5
    ws.row_dimensions[4].height = 36
    ws.sheet_format.defaultRowHeight = 20
    ws.freeze_panes = f"{col(freeze + 1)}5"
    ws.print_title_rows = "1:4"
    ws.print_title_cols = f"A:{col(freeze)}"
    count = 0
    for count, row in enumerate(data, 1):
        assert len(row) == len(widths), (name, row, specs)
        lines = 1
        for i, val in enumerate(row, 1):
            bg, fg = (WHITE if count % 2 else "F3F7FB"), DARK
            fmt = formats[i - 1]
            if isinstance(val, tuple):
                fg = BLUE
            elif val in ("上调", "正向", "升高"):
                bg, fg = "FDEBE6", "A13826"
            elif val in ("下调", "负向", "降低"):
                bg, fg = "E2EEFA", BLUE
            elif val in ("通过", "是"):
                bg, fg = "E1F3ED", "21685C"
            elif val in ("未达阈值", "缺失", "待复核", "未覆盖"):
                bg, fg = "FFF2DE", "854811"
            raw = val[0] if isinstance(val, tuple) else val
            wrap = isinstance(raw, str) and width(raw) > (widths[i - 1] - 3) * 0.91
            if wrap:
                lines = max(lines, math.ceil(width(raw) / ((widths[i - 1] - 3) * 0.86)))
            cell = paint(
                ws.cell(count + 4, i),
                val,
                bg,
                fg,
                i == 1 or fg != DARK,
                10,
                "right" if fmt else "left",
                wrap,
            )
            if fmt:
                cell.number_format = fmt
        if lines > 1:
            ws.row_dimensions[count + 4].height = 16 * lines + 5
    assert count > 0
    ws.auto_filter.ref = f"A4:{col(len(widths))}{count + 4}"
    nav.append((category, name, summary, count))


diseases = index(read(SOURCE_REGISTRY / "tables" / "diseases.tsv"), "disease_id")


def names(ids):
    return "、".join(diseases[k]["disease"] for k in ids.split("|") if k)


jobs = index(read("design/analyses.tsv"), "job")
sources = index(read("design/sources.tsv"), "file_id")
panel = index(read("design/frozen_panel.tsv"), "symbol")
all_genes = list(read("results/discovery_universe.tsv.gz"))
strict = [r for r in all_genes if num(r["iut_bh"]) < 0.05]
markers = results("marker_evidence")
scores = index(results("score_effects"), "contrast")
models = index(results("contrasts"), "contrast")
coverage = index(results("coverage"), "job")
projects = list(read("intake/projects.tsv"))
clues = list(read("intake/contrasts.tsv"))
stats = json.loads((ROOT / "intake/summary.json").read_text())
corr, pasi = results("skin_blood_correlation"), results("pasi_models")
assert (
    len(jobs) == 18 and len(sources) == 16 and len(set(x["project"] for x in jobs.values())) == 14
)
assert len(scores) == 34 and scores.keys() == models.keys()
assert len(panel) == 101 and len(all_genes) == 15223 and len(strict) == 5
assert set(panel) == {r["symbol"] for r in all_genes if r["candidate"] == "1"}
assert sum(z["symbol"] in panel for z in strict) == 3
assert len(markers) == len({(r["contrast"], r["symbol"]) for r in markers}) == 3434
assert sum(int(s["selected_columns"]) for s in sources.values()) == 2198
assert len(projects) == 1131 and len(clues) == 183
assert sum(x["direction"] == "1" for x in panel.values()) == 78
assert all(num(x["q"]) >= 0.05 for x in corr + pasi)

tissues = dict(
    skin="皮肤",
    brain="脑",
    synovium="滑膜",
    urine="尿液",
    duodenum="十二指肠",
    colon="结肠",
    sputum="痰液",
    rectum="直肠",
    airway="气道",
    blood="血液",
    endometrium="子宫内膜",
    blood_plasma="血浆",
    muscle="肌肉",
    ileum="回肠",
    intestine="肠道",
    bone_marrow="骨髓",
    kidney="肾脏",
    serum="血清",
    gingiva="牙龈",
    whole_blood="全血",
    nasal="鼻腔",
    oral_mucosa="口腔黏膜",
    periodontal_tissue="牙周组织",
    salivary_gland="唾液腺",
    adipose="脂肪",
    PBMC="外周血单个核细胞",
    liver="肝脏",
    central_airway="中央气道",
    peripheral_airway="外周气道",
    lesional_skin="皮损",
    colon_mucosa="结肠黏膜",
)
role = dict(
    discovery="发现",
    context="参照",
    held_out="口腔留出",
    sensitivity="敏感性",
    treatment="主要治疗比较",
    tx_arms="治疗分组",
    skin_blood="皮损与全血",
    skin_repeat="复现组皮损",
    longitudinal="纵向随访",
    replication="研究内复现",
)
alignment = dict(
    manual_format_or_summary="人工核对格式",
    matrix_labels_unverified="矩阵标签待核对",
    one_matrix_all_ids="单表覆盖",
    multi_matrix_all_ids="多表覆盖",
    partial_matrix_ids="矩阵部分覆盖",
    partial_sample_files="部分单样本文件",
    per_sample_ids="单样本文件覆盖",
)
stage = dict(
    design_review="核对设计",
    scope_review="核对范围",
    overlap_review="复核重叠",
    paired_pilot="配对试点",
    metadata_review="核对注释",
    assay_review="核对检测平台",
    donor_review="核对供者",
    population_review="核对人群",
    priority_manual_review="优先人工核对",
    resolve_matrix="核对矩阵",
    review_design="核对设计",
)
arms = dict(
    adalimumab="阿达木单抗",
    ustekinumab="乌司奴单抗",
    etanercept="依那西普",
    certolizumab="培塞利珠单抗",
    golimumab="戈利木单抗",
    placebo="安慰剂",
    case="病例",
    control="对照",
    gingivitis="牙龈炎",
)
tech = dict(
    GPL570_linear="GPL570 线性强度转 log₂",
    GPL570="GPL570 芯片",
    GPL13158="GPL13158 芯片",
    ESTIMATE="RNA 测序估计计数",
    SYMBOL="RNA 测序基因符号计数",
    ENSEMBL="RNA 测序 Ensembl 计数",
)
notes = dict(
    UC_colon="基线病例与健康对照。与 GSE207022 的健康对照可能重叠。",
    RA_synovium="晚期病例。供者身份尚未完全确认，按样本解释。",
    PSO_lesion="基线皮损，调整性别。",
    UC_baseline="含 87 份基线病例与 21 份健康样本。65 份基线病例另用于配对。",
    CD_rectum="健康对照与 GSE206285 存在复用风险，仅作参照。",
    HS_blood="年龄和性别信息有限。",
    PSO_blood="仅基线。",
    ASTH_central="调整年龄与性别，两处气道可能来自同一受试者。",
    ASTH_peripheral="调整年龄与性别，两处气道分开比较。",
    RA_tx="46 对滑膜。43 对两次取材的关节类别一致。无安慰剂组。",
    UC_tx="6 周完整配对。42 人用戈利木单抗，23 人用安慰剂。",
    PSO_tx_skin="PSORT-D，与全血同一批 60 人，基线、第 1 周及第 12 周。",
    PSO_tx_blood="PSORT-D，与皮损同一批 60 人。",
    PSO_tx_repeat="PSORT-R，同一研究中另一批 51 人。仅有皮损。",
    PD_RNA="含牙龈炎组，两个比较共享健康对照。调整年龄、性别和批次。",
    PD_RNA_2="仅保留牙周炎与健康牙龈。",
    PD_sites="同一患者同类位点先求平均，再计算病变与参考位点之差。",
    PD_replace="与 GSE16134 可能重叠，仅作替换分析。",
)


def unit(j):
    return "样本" if jobs[j]["unit"] == "sample" else "受试者"


def desc(s):
    t, j = s["term"], s["job"]
    if t in ("case_control", "gingivitis_control"):
        return ["横断面组间", ("牙龈炎" if t == "gingivitis_control" else "病例") + " 减 健康对照"]
    if t == "affected_reference":
        return ["同人位点配对", "病变位点 减 参考位点"]
    if t in ("time_by_drug", "stem_adjusted"):
        return [
            "组间变化之差",
            "第 6 周相对基线的变化，戈利木单抗减安慰剂"
            + ("，调整 CEL 前缀" if t == "stem_adjusted" else ""),
        ]
    if "_week" in t:
        a, w = t.split("_week")
        return ["组内前后", f"{arms[a]}，第 {w} 周减基线"]
    a = {"post_pre": "全部治疗者", "same_joint": "同类关节"}.get(t, arms.get(t))
    assert a
    return ["组内前后", f"{a}，第 {6 if j == 'UC_tx' else 12} 周减基线"]


def context(s):
    j = s["job"]
    a = jobs[j]
    return [
        j,
        accession(a["project"]),
        tissues[a["tissue"]],
        *desc(s),
        unit(j),
        int(s["n1"]),
        int(s["n0"]) or None,
    ]


def significance(q):
    return "仅描述" if q is None else "通过" if q < 0.05 else "未达阈值"


def effect_direction(x):
    return "未覆盖" if x is None else "升高" if x > 0 else "降低" if x < 0 else "无变化"


cat = "数据筛选"


def flow():
    for k, s in stats.items():
        if not isinstance(s, dict):
            continue
        a = s["project_alignments"]
        yield [
            "合计" if k == "all" else k,
            s["projects"],
            s["distinct_objects"],
            s["result_files"],
            s["annotations"],
            a["one_matrix_all_ids"],
            a["multi_matrix_all_ids"],
            s["n_geo_gsm"],
            s["n_geo_gsm_in_matrices"],
            s["n_contrasts"],
            s["n_contrast_projects"],
            s["n_contrast_diseases"],
            s["contrast_alignment"]["one_matrix_all_ids"],
        ]


table(
    cat,
    "分流总览",
    "两类转录组从项目到比较线索",
    "第一阶段 331 条比较线索中，本轮覆盖 183 条。160 条至少缺少一条供者编码，17 条在单表定位全部相关列且供者编码齐全。分项按各自范围去重。",
    "第一阶段登记类别:32|项目:11:n|文件对象:13:n|结果文件:13:n|注释文件:12:n|项目单表覆盖:16:n|项目多表覆盖:16:n|去重 GSM:14:n|矩阵覆盖 GSM:17:n|比较线索:12:n|涉及项目:12:n|涉及病种:12:n|单表覆盖比较:16:n",
    flow(),
)
used = Counter(r["project"] for r in jobs.values())
table(
    cat,
    "项目清单",
    "逐项目核对标本标签、矩阵和风险标记",
    "分流沿用第一阶段登记。候选矩阵可定位列名，仍须复核物种、人群、检测技术、表达值和供者独立性。点击带下划线的登记号打开公开项目。",
    "登记号:24|登记类别:26|疾病:32|初筛队列:19|本轮分析子集数:17:n|参考编号覆盖:23|参考单位:18|参考编号数:14:n|候选矩阵数:14:n|单表最多定位:16:n|多表合计定位:16:n|按样本文件定位:18:n|文件数:11:n|平台:28|来源库:20|病种编码:23|风险标记原文:56|登记标题:86|来源分组键:39",
    (
        [
            ref(r["project"]),
            r["modality"],
            names(r["disease_ids"]),
            stage[r["review_stage"]],
            used[r["project"]],
            alignment[r["alignment"]],
            r["reference_unit"],
            *nums(
                r,
                "n_reference_ids n_matrix_candidates best_matrix_n_ids all_matrices_n_ids sample_file_n_ids n_files",
            ),
            r["platforms"],
            r["source"],
            r["disease_ids"],
            r["risk_flags"],
            r["title"],
            r["block_id"],
        ]
        for r in projects
    ),
)
table(
    cat,
    "比较线索",
    "病例和健康标签的初筛记录",
    "两侧数量均按 GSM 标签。供者编码仅供核查，重复或跨组编码需追溯设计。183 条线索与下游 34 个比较覆盖范围不同，下游还包括治疗和同人配对。",
    "登记号:24|疾病:24|组织:22|初筛队列:19|参考编号覆盖:22|病例 GSM:13:n|健康标签 GSM:16:n|病例编码:13:n|健康编码:13:n|缺供者编码:15:n|重复编码计数:17:n|共享编码数:14:n|定位病例:13:n|定位健康:13:n|已知批次标签数:18:n|有批次记录:15:n|有年龄记录:15:n|有性别记录:15:n|平台:24|登记类别:29|风险标记原文:56|比较键:46",
    (
        [
            ref(r["project"]),
            names(r["disease_id"]),
            tissues[r["tissue"]],
            stage[r["queue"]],
            alignment[r["alignment"]],
            *nums(
                r,
                "case_gsm healthy_label_gsm n_case_codes n_healthy_codes n_unmapped n_repeats n_shared_codes linked_case linked_healthy n_batches n_with_batch n_with_age n_with_sex",
            ),
            r["platform"],
            r["modality"],
            r["risk_flags"],
            r["contrast_key"],
        ]
        for r in clues
    ),
    2,
)
table(
    cat,
    "分析子集",
    "14 个项目、16 份表达矩阵和 18 个子集",
    "按来源文件与列去重后共 2,198 列。按子集计 2,263 列次，含 65 份复用基线。重复访视、同人多组织和按样本报告的项目均影响计数，不能把各行相加当作独立人数。",
    "子集:24|登记号:23|病种:23|组织:16|用途:17|输入列数:13:n|分析单位:13|单位数:13:n|比较数:12:n|矩阵类型:29|设计与限制:59|来源矩阵:48",
    (
        [
            j,
            ref(r["project"]),
            names(r["disease"]),
            tissues[r["tissue"]],
            role[r["role"]],
            int(r["n_input"]),
            unit(j),
            int(r["n_units"]),
            sum(x["job"] == j for x in scores.values()),
            tech[r["technology"]],
            notes[j],
            r["filename"],
        ]
        for j, r in jobs.items()
    ),
    2,
)

cat = "表达分析"
base = "子集:24|登记号:22|组织:15|比较类型:19|效应方向定义:41|单位:13|第一组或配对数:18:n|第二组数:12:n|"
table(
    cat,
    "差异表达",
    "34 个比较的全特征检验与上下调计数",
    "正值表示按效应方向定义相减后大于零。上调、下调均要求本次比较内 BH < 0.05。幅度达标还要求绝对 log₂ 效应 ≥ 0.5。拟合范围可包含其他组、其他访视或聚合列。",
    base
    + "受检特征:14:n|唯一映射:14:n|上调:12:n|下调:12:n|总显著:12:n|幅度达标:14:n|拟合列数:14:n|拟合单位数:15:n|比较键:48|结果表相对路径:58",
    (
        [
            *context(scores[k]),
            *nums(r, "n_test mapped n_up n_down"),
            int(r["n_up"]) + int(r["n_down"]),
            *nums(r, "n_effect n_fit_columns n_model_units"),
            k,
            f"results/{r['job']}/{r['term']}.tsv.gz",
        ]
        for k, r in models.items()
    ),
    2,
)
table(
    cat,
    "评分效应",
    "34 个比较的研究内相对表达评分",
    "效应单位为百分位点，正值表示评分升高。组内随访只报配对数。HC3 标准误，双侧检验，在每个检验族内进行 BH 校正。发现组参与选基因，仅描述，区间未校正筛选偏倚。",
    base
    + "评分差:13:d|方向:13|区间下限 95%:16:d|区间上限 95%:16:d|标准误:13:d|P 值:14:q|族内 BH:14:q|BH < 0.05:15|检验族:19|评分拟合单位:16:n|比较键:48",
    (
        [
            *context(r),
            num(r["estimate"]),
            effect_direction(num(r["estimate"])),
            *nums(r, "lo hi se p q_family"),
            significance(num(r["q_family"])),
            role[r["family"]],
            int(r["n_fit"]),
            k,
        ]
        for k, r in scores.items()
    ),
    2,
)
gene_spec = "基因:20|三组方向:15|入选评分:13|交并检验:15|交并 P 值:15:q|交并 BH:15:q|最小绝对效应:17:d|最大组内 BH:16:q|结肠效应:15:d|结肠 BH:14:q|滑膜效应:15:d|滑膜 BH:14:q|皮损效应:15:d|皮损 BH:14:q|冻结权重:15:w"


def gene_row(r):
    s = r["symbol"]
    return [
        s,
        {"1": "上调", "-1": "下调", "0": "方向不一"}[r["direction"]],
        yn(s in panel),
        significance(num(r["iut_bh"])),
        *nums(
            r,
            "iut_p iut_bh min_abs max_study_bh UC_colon_effect UC_colon_fdr RA_synovium_effect RA_synovium_fdr PSO_lesion_effect PSO_lesion_fdr",
        ),
        num(panel[s]["weight"]) if s in panel else None,
    ]


table(
    cat,
    "候选基因",
    "冻结的 101 个候选基因与评分方向",
    "结肠、滑膜和皮损各自病例减健康对照。三个比较均 BH < 0.05，绝对 log₂ 效应均 ≥ 0.5，且方向一致。上调 78 个，下调 23 个。各子集按覆盖成员重新等权。",
    gene_spec,
    (gene_row(r) for r in all_genes if r["symbol"] in panel),
)
table(
    cat,
    "交并检验",
    "在全部共同受检基因中校正后通过的 5 个基因",
    "按 15,223 个共同受检基因做同向交并检验，BH < 0.05。与评分候选重叠 3 个。FGF13 和 PRKAA2 的最小绝对效应低于 0.5，故未纳入评分。",
    gene_spec,
    map(gene_row, strict),
)
table(
    cat,
    "共同受检基因",
    "15,223 个基因的完整发现结果",
    "每个组织报告病例减健康对照的 log₂ 效应与该比较内的 BH 校正值。交并检验使用三个比较的单侧 P 值，按全表校正。可分别筛选入选评分及通过交并检验的基因。",
    gene_spec,
    map(gene_row, all_genes),
)


def marker_rows():
    for r in markers:
        s = scores[r["contrast"]]
        x = num(r["effect"])
        yield [
            r["symbol"],
            s["job"],
            *desc(s),
            "上调" if r["direction"] == "1" else "下调",
            effect_direction(x),
            x,
            *nums(r, "lo hi se p fdr"),
            significance(num(r["fdr"])) if x is not None else "未覆盖",
            r["contrast"],
        ]


table(
    cat,
    "候选逐项效应",
    "101 个候选在 34 个比较中的逐项效应和不确定性",
    "冻结方向来自三个发现比较。实测方向只反映本次效应的符号。BH 值在本次比较全部受检特征中校正。未覆盖项的效应和检验值均留空，不按零处理。",
    "基因:20|子集:23|比较类型:19|效应方向定义:42|冻结方向:15|实测方向:15|log₂ 效应:15:d|区间下限 95%:16:d|区间上限 95%:16:d|标准误:14:d|P 值:14:q|比较内 BH:16:q|BH < 0.05:15|比较键:48",
    marker_rows(),
    2,
)

cat = "纵向随访"
treatment = dict(
    PSO_tx_skin="PSORT-D 皮损",
    PSO_tx_blood="PSORT-D 全血",
    PSO_tx_repeat="PSORT-R 皮损",
    skin_minus_blood="PSORT-D 皮损变化减全血变化",
)
versions = dict(
    score="按各组织可用基因",
    common_score="共同背景与 95 个候选",
    author_score="作者归一化矩阵",
    within_group_filter="排除组内标记者后",
)
table(
    cat,
    "皮损与全血",
    "第 1 周评分变化的同人相关性",
    "PSORT-D 共 60 人。各药物组分别计算第 1 周减基线的变化，再比较皮损与全血。按患者重抽样 5,000 次估计区间。每种评分方案内对两组做 BH 校正。复现组仅有皮损。",
    "药物组:21|评分方案:29|配对人数:14:n|Spearman ρ:18:d|区间下限 95%:17:d|区间上限 95%:17:d|P 值:14:q|方案内 BH:15:q|BH < 0.05:16",
    (
        [
            arms[r["arm"]],
            versions[r["panel"]],
            *nums(r, "n rho lo hi p q"),
            significance(num(r["q"])),
        ]
        for r in corr
    ),
)
table(
    cat,
    "PASI关联",
    "第 1 周评分变化与第 12 周银屑病面积和严重程度指数改善",
    "改善量为基线 PASI 减第 12 周 PASI。斜率为第 1 周相对基线的评分变化每增加 1 个百分位点，改善量的平均变化。调整基线 PASI 和基线评分。六次检验合并做 BH 校正。",
    "队列与组织:23|药物组:21|人数:11:n|斜率:14:d|区间下限 95%:17:d|区间上限 95%:17:d|HC3 标准误:15:d|P 值:14:q|六项 BH:14:q|BH < 0.05:17|子集:24",
    (
        [
            treatment[r["job"]],
            arms[r["arm"]],
            *nums(r, "n estimate lo hi se p q"),
            significance(num(r["q"])),
            r["job"],
        ]
        for r in pasi
    ),
)
table(
    cat,
    "配对敏感性",
    "同一患者随访减基线及两个组织变化之差",
    "事后复核，给出配对差值的均值和普通 t 区间。主表采用 HC3 标准误，区间会有差别。两个组织变化之差使用共同背景和相同的 95 个候选。排除标记者只用于敏感性分析。",
    "队列与组织:38|药物组:22|周次:11:n|评分或筛选方案:30|配对人数:14:n|平均变化:14:d|区间下限 95%:17:d|区间上限 95%:17:d|中位变化:14:d|下降人数:14:n|上升人数:14:n",
    (
        [
            treatment[r["job"]],
            arms[r["arm"]],
            int(r["week"]),
            versions[r["check"]],
            *nums(r, "n mean lo hi median n_decreased n_increased"),
        ]
        for r in results("paired_sensitivity")
    ),
)


def negatives():
    for s in scores.values():
        if s["q_family"] and num(s["q_family"]) >= 0.05:
            yield [
                "评分差",
                s["job"],
                desc(s)[1],
                role[s["family"]],
                *nums(s, "estimate lo hi p q_family"),
                "百分位点",
            ]
    for r in corr:
        yield [
            "皮损与全血",
            "PSORT-D",
            arms[r["arm"]] + "，第 1 周两组织变化",
            versions[r["panel"]],
            *nums(r, "rho lo hi p q"),
            "Spearman ρ",
        ]
    for r in pasi:
        yield [
            "PASI 改善",
            treatment[r["job"]],
            arms[r["arm"]] + "，第 1 周变化与第 12 周改善",
            "六项 PASI 模型",
            *nums(r, "estimate lo hi p q"),
            "PASI 分 / 百分位点",
        ]


table(
    cat,
    "阴性结果",
    "未达到预设校正阈值的评分与临床关联",
    "按原检验族筛选 BH ≥ 0.05 的比较，并保留点估计和区间。不能据此排除有意义的变化或判定两组等效。未覆盖的基因、仅描述的发现评分及逐基因检验不在此表中。",
    "结果类型:18|子集或队列:24|比较内容:49|检验族:30|估计值:15:d|区间下限 95%:17:d|区间上限 95%:17:d|P 值:14:q|原检验族 BH:17:q|量纲:25",
    negatives(),
)

cat = "质量复核"
qc = defaultdict(list)
for line in read("results/all_sample_qc.tsv"):
    qc[line["job"]].append(
        {
            k: num(line[k])
            for k in "raw_features tested_features median_r PC1_var PC2_var review".split()
        }
    )
gqc = results("qc_by_group")
assert sum(len(v) for v in qc.values()) == sum(int(v["n_input"]) for v in jobs.values()) == 2263
assert sum(int(r["global_flags"]) for r in gqc) == 127


def quality():
    for j, job in jobs.items():
        a, b = qc[j], coverage[j]
        assert len(a) == int(job["n_input"])
        med = [x["median_r"] for x in a]
        flags = sum(x["review"] for x in a)
        assert flags == sum(int(r["global_flags"]) for r in gqc if r["job"] == j)
        yield [
            j,
            len(a),
            flags,
            flags / len(a),
            sum(int(r["within_flags"]) for r in gqc if r["job"] == j),
            *nums(a[0], "raw_features tested_features"),
            median(med),
            min(med),
            *nums(a[0], "PC1_var PC2_var"),
            *nums(b, "n_panel n_found proportion common_n"),
            b["missing"].replace("|", "  "),
        ]


table(
    cat,
    "子集质控",
    "表达矩阵、异常列与评分覆盖",
    "全子集标记 127 列次，主分析保留。分层标记按组别和访视重新计算。样本相关指每列与该子集其他列的相关系数中位数。PC1 和 PC2 来自方差最高的 2,000 个特征。",
    "子集:24|输入列:13:n|全局标记:13:n|标记占比:14:p|分层标记:13:n|原始特征:14:n|受检特征:14:n|样本相关中位数:18:d|样本相关最小值:18:d|PC1 解释率:15:p|PC2 解释率:15:p|评分候选:14:n|覆盖基因:14:n|覆盖率:13:p|三表共同候选:18:n|未覆盖基因:58",
    quality(),
)


def grouped_qc():
    for r in gqc:
        j = r["job"]
        a = arms[r["arm"]]
        if j in ["PD_sites", "PD_replace"]:
            a = "病变位点" if r["arm"] == "case" else "参考位点"
        w = r["visit"]
        yield [
            j,
            a,
            {"": "横断面", "post": "第 12 周", "pre": "基线", "0": "基线"}.get(w, f"第 {w} 周"),
            *nums(r, "n_samples n_codes"),
            unit(j),
            *nums(r, "global_flags within_flags median_correlation min_correlation"),
        ]


table(
    cat,
    "分组质控",
    "按组别和访视检查异常标记是否集中",
    "同一患者可能在多个访视、位点或组织中出现。按样本分析时编号数为样本编号数。分层标记用于查找极端样本，不等于剔除数。分层内少于 5 列时不作该项标记。",
    "子集:24|组别:22|访视:15|输入列:13:n|不同编号数:15:n|编号单位:16|全局标记:14:n|分层标记:14:n|样本相关中位数:20:d|样本相关最小值:20:d",
    grouped_qc(),
)
table(
    cat,
    "归一化复核",
    "PSORT 复算矩阵和作者归一化矩阵的列内基因排序",
    "按列名匹配 513 个入选列。每列仅用两表共同映射的基因计算 Spearman 相关。排序吻合仍可能存在数值或参考背景差异。作者矩阵仅用于敏感性分析。",
    "子集:24|作者矩阵:33|核对列数:13:n|共同基因:14:n|作者矩阵覆盖候选:21:n|ρ 中位数:15:w|ρ 最小值:15:w|作者矩阵 SHA-256:78|文件索引:78",
    (
        [
            r["job"],
            r["source_file"],
            *nums(r, "n n_common n_found median_rho min_rho"),
            r["sha256"],
            r["file_id"],
        ]
        for r in results("normalized_check")
    ),
)
table(
    cat,
    "对照来源复核",
    "同一平台对照的跨研究相似性",
    "在唯一映射探针全集和两半各自计算互为最近邻的对照列。GSE206285 与 GSE207022 有 18 对稳定匹配，保守处理为可能复用。相关性不能用来认定供者身份。",
    "项目甲:19|项目乙:19|第一半探针:16:n|第二半探针:16:n|全集匹配:14:n|第一半匹配:16:n|第二半匹配:16:n|三者稳定匹配:18:n|最小 r:13:d|中位 r:13:d|最大 r:13:d",
    (
        [
            r["study_a"],
            r["study_b"],
            *nums(
                r,
                "n_probes_set1 n_probes_set2 mutual_all mutual_set1 mutual_set2 concordant_all_three min_r median_r max_r",
            ),
        ]
        for r in read("annotation/control_stability.tsv")
    ),
)

table(
    cat,
    "逐一去掉对照",
    "结肠及滑膜发现队列的事后敏感性分析",
    "每次只去掉一份对照，重拟合该研究并重算联合校正。103 个基因方向始终不变。滑膜仅 7 份对照，5 个联合显著基因均未在全部 7 次重算中通过校正。",
    "子集:22|基因:17|重算次数:13:n|原方向:12:n|原效应:14:d|原评分候选:16:n|原联合 q:14:q|原联合显著:16:n|最小效应:14:d|最大效应:14:d|最小联合 q:14:q|最大联合 q:14:q|方向保持次数:17:n|达到候选标准次数:21:n|联合显著次数:17:n",
    (
        [
            r["job"],
            r["symbol"],
            *nums(
                r,
                "n_loo original_direction original_effect original_candidate original_iut_q original_iut min_effect max_effect min_iut_q max_iut_q n_same_direction n_candidate n_iut_significant",
            ),
        ]
        for r in results("control_influence")
    ),
    2,
)

table(
    cat,
    "更换发现队列",
    "每次移除一个发现队列后重新选取评分基因",
    "事后分析。固定 15,223 个共同基因，按其余两个队列重新筛选。仅比较方向和幅度，不重新做显著性检验。各评分基因构成与分母不同。原面板为主分析。",
    "比较键:48|移除的发现队列:26|候选数:14:n|覆盖数:14:n|覆盖率:14:p|达到覆盖要求:18|分数差:15:d",
    (
        [
            r["contrast"],
            {
                "none": "无（原面板）",
                "UC_colon": "结肠（溃疡性结肠炎）",
                "RA_synovium": "滑膜（类风湿关节炎）",
                "PSO_lesion": "皮损（银屑病）",
            }[r["omitted"]],
            *nums(r, "n_selected n_found proportion"),
            yn(r["eligible"] == "1"),
            num(r["estimate"]),
        ]
        for r in results("panel_dependence")
    ),
    1,
)

cat = "来源与方法"


def source_rows():
    for k, r in sources.items():
        targets = [j for j, v in jobs.items() if v["file_id"] == k]
        a = jobs[targets[0]]
        assert all(jobs[j]["filename"] == r["filename"] for j in targets)
        yield [
            ref(a["project"]),
            r["filename"],
            "、".join(targets),
            *nums(r, "n_features source_columns selected_columns"),
            r["sha256"],
            k,
            link_for(a["project"]),
        ]


table(
    cat,
    "来源矩阵",
    "16 份表达输入矩阵与公开登记链接",
    "点击登记号查看原研究。按文件去重统计入选列。SHA-256 用于核对输入文件内容，文件索引用于在第一阶段登记表中查找对象。作者归一化复核矩阵单列在归一化复核页。",
    "登记号:23|输入矩阵文件名:49|使用子集:40|来源特征:15:n|原表列数:14:n|入选列数:14:n|内容 SHA-256:78|文件索引:78|项目网址:75",
    source_rows(),
)
table(
    cat,
    "注释来源",
    "探针归属和基因符号所用参考表",
    "点击平台名称打开来源。SOFT 本地仅保留平台表，哈希针对本地缓存。GPL570 和 GPL13158 依据平台加探针编号匹配，剔除对照、多重映射和缺失归属等探针。",
    "平台或版本:21|来源类型:16|标题:62|原注释日期:21|缓存 SHA-256:78|来源网址:88",
    (
        [
            (r["platform"], r["url"]),
            r["source"],
            r["title"],
            r["date"],
            r["cached_sha256"],
            r["url"],
        ]
        for r in read("annotation/mapping_sources.tsv")
    ),
)
table(
    cat,
    "方法与边界",
    "数据口径、检验方法及结果使用限制",
    "本工作簿只展示汇总统计。复核可从相对路径中的设计和结果文件开始。表内所有区间均为 95% 区间，多重比较校正方法为 Benjamini–Hochberg（BH）。",
    "条目:23|口径和解释:91|复核依据:47",
    [
        [
            "工作范围",
            "本轮只筛查已登记的 bulk RNA 测序和表达芯片。数据来自公开研究。分析前固定探索方案，尚无外部预注册。",
            "design/analysis_plan.md",
        ],
        [
            "登记与入选",
            "初始筛查依据表头、数值预览与来源注释。对分选细胞、靶向检测、人群来源及其他风险逐项核查。分析子集从可复核的设计中选取。",
            "intake/README.md",
        ],
        [
            "留待核对",
            "GSE132006 属靶向面板。GSE182797 提取说明含两份 RNA 混池，样本与供者关系仍需核查。",
            "annotation/README.md",
        ],
        [
            "计数单位",
            "GSE77298、GSE92415 的横断面比较及牙龈 RNA 测序 GSE173078、GSE223924 均按样本解释。GSE92415 的纵向比较仅使用完整匹配的 65 对。跨研究没有统一的供者去重。",
            "design/analyses.tsv",
        ],
        [
            "芯片",
            "按平台保留唯一归属探针，同一基因在每份标本内取探针中位数。对 GSE77298 线性信号取 log₂(x+1)。对其余芯片沿用来源对数强度，用 limma 拟合。",
            "scripts/02_models.R",
        ],
        [
            "测序",
            "用 edgeR filterByExpr 过滤低表达，TMM 标准化及 limma-voom 拟合。PSORT 使用 tximport 的基因估计计数，保留小数。有效长度如何校正仍有不确定性。",
            "scripts/02_models.R",
        ],
        [
            "差异模型",
            "每次比较在全部受检特征内校正，包括无法唯一映射的特征。配对表达模型按人处理重复观测。分药物效应可基于联合模型拟合。",
            "results/contrasts.tsv",
        ],
        [
            "交并检验",
            "每个基因分别取三项上调单侧 P 值的最大值及三项下调单侧 P 值的最大值。取二者中较小者乘 2，封顶为 1，再对全部共同受检基因做 BH 校正。",
            "scripts/03_freeze.R",
        ],
        [
            "评分",
            "在每列唯一映射基因中取平均秩。用（秩减 0.5）除以背景基因数，再减 0.5，乘冻结方向，在可用候选中取平均并乘 100。覆盖率至少 70%，可用基因至少 5 个。",
            "scripts/04_score.R",
        ],
        [
            "评分推断",
            "同人前后先求差值。评分效应与 PASI 斜率用 HC3 稳健标准误。按检验族分别校正。只在研究内解释相对变化，评分无临床阈值。",
            "results/score_effects.tsv",
        ],
        [
            "口腔留出",
            "GSE173078 两个比较共享健康对照。牙龈位点配对与不同受试者的病例对照回答不同问题。GSE10334 仅作替换分析。",
            "design/analysis_plan.md",
        ],
        [
            "药物解释",
            "类风湿研究无安慰剂组。PSORT 按实际用药分层，不据此比较药物优劣。结肠研究主要检验两组变化之差，调整 CEL 前缀仅作技术敏感性分析。",
            "evidence/paired_sources.md",
        ],
        [
            "质控标记",
            "用中位数和 MAD 计算稳健标准分。样本相关中位数或适用时的 log₂ 文库量低于 −4 个单位，或前三个主成分任一绝对标准分超过 5 时标记。",
            "scripts/02_models.R",
        ],
        [
            "敏感性",
            "分层标记在组别和访视内重算。PSORT 排除分层标记者的分析按子集排除该人所有访视。另比较作者归一化矩阵及相同基因背景。",
            "scripts/06b_sensitivity.py",
        ],
        [
            "阴性结果",
            "检验未达阈值可能受样本量、测量精度与组织异质性影响。评估效应量时一并查看区间。关联不能直接支持因果或临床预测。",
            "results/pasi_models.tsv",
        ],
    ],
)

setup(home, NAVY)
home.sheet_properties.tabColor = GOLD
for i, n in enumerate((9, 18, 23, 15, 23, 19, 22, 20), 1):
    home.column_dimensions[col(i)].width = n
strip(home, 1, 1, 8, "HiMOHub     /     第二阶段分析与质控", NAVY, WHITE, True, 20)
strip(
    home,
    2,
    1,
    8,
    "公开人类炎症转录组     ·     2026 年 12 月 17 日     ·     表达芯片与 bulk RNA 测序     ·     仅含研究及组别汇总",
    BLUE,
    WHITE,
    False,
    11,
)
home.row_dimensions[1].height = 48
home.row_dimensions[2].height = 27
home.row_dimensions[3].height = 7
for i, (val, label, tint, color) in enumerate(
    [
        ("1,131", "登记项目", "EAF3FA", BLUE),
        ("183", "初筛比较线索", "F0EDF9", PURPLE),
        ("14  /  18", "分析项目  /  子集", "E6F4F0", "21685C"),
        ("34", "表达与评分比较", "FFF1DD", "95561E"),
    ]
):
    strip(home, 4, 1 + 2 * i, 2 + 2 * i, val, tint, color, True, 19, "center")
    strip(home, 5, 1 + 2 * i, 2 + 2 * i, label, tint, DARK, False, 11, "center")
home.row_dimensions[4].height = 36
home.row_dimensions[5].height = 24
home.row_dimensions[6].height = 7
for k, (topic, summary, target) in enumerate(
    [
        (
            "共同信号",
            "101 个评分候选与 5 个联合显著基因重合 3 个。逐一去掉滑膜对照后，5 个基因的方向一致，显著性不稳定。",
            "逐一去掉对照",
        ),
        (
            "口腔留出",
            "两个牙周炎病例对照比较的评分差均为正，仅 GSE223924 达到阈值。同人病变牙龈位点评分也较高。",
            "评分效应",
        ),
        (
            "治疗随访",
            "银屑病两批皮损第 12 周评分下降。第 1 周皮损与全血变化的相关性及六项 PASI 关联均未达阈值。",
            "皮损与全血",
        ),
        (
            "组间证据",
            "溃疡性结肠炎两组评分均下降。第 6 周组间变化之差为 −0.55 个百分位点，95% 区间为 −2.57 至 1.48。",
            "阴性结果",
        ),
    ],
    7,
):
    strip(home, k, 1, 2, (topic, target), PALE, BLUE, True, 11)
    strip(home, k, 3, 8, summary, PALE, DARK, False, 11, wrap=True)
    home.row_dimensions[k].height = 32
home.row_dimensions[11].height = 8
for start, end, label in [
    (1, 1, "序号"),
    (2, 2, "类别"),
    (3, 3, "点击进入"),
    (4, 4, "记录行数"),
    (5, 8, "内容与用途"),
]:
    strip(home, 12, start, end, label, NAVY, WHITE, True, 10, "center")
home.row_dimensions[12].height = 27
for i, (section, title, what, n) in enumerate(nav, 1):
    row = 12 + i
    bg = WHITE if i % 2 else PALE
    paint(home.cell(row, 1), f"{i:02d}", bg, DARK, False, 10, "center")
    paint(home.cell(row, 2), section, CATEGORIES[section], WHITE, True, 10, "center")
    paint(home.cell(row, 3), (title, title), bg, BLUE, True, 11)
    paint(home.cell(row, 4), n, bg, NAVY, True, 11, "center").number_format = INT
    strip(home, row, 5, 8, what, bg, DARK, False, 10, wrap=True)
    home.row_dimensions[row].height = 27
home.freeze_panes = "A3"
home.page_setup.fitToHeight = 1
wb.properties.title = "HiMOHub 第二阶段分析与质控"
wb.properties.creator = "HiMOHub"
OUT.parent.mkdir(exist_ok=True)
wb.save(OUT)
with ZipFile(OUT) as z:
    assert z.testzip() is None
check = load_workbook(OUT, read_only=False)
assert check.sheetnames == ["首页"] + [r[1] for r in nav]
for i, (_, name, _, n) in enumerate(nav, 1):
    sheet = check[name]
    assert check["首页"].cell(12 + i, 3).hyperlink.location == f"'{name}'!A1"
    assert sheet["A1"].hyperlink.location == "'首页'!A1"
    assert sheet.max_row == n + 4 and sheet.freeze_panes
    assert sheet.auto_filter.ref == f"A4:{col(sheet.max_column)}{n + 4}"
    assert all(c.data_type != "f" for c in sheet._cells.values())
check.close()
print(f"已复核 {OUT}，含首页及 {len(nav)} 张表，共 {sum(r[3] for r in nav):,} 行汇总记录。")
