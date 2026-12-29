"""Research-facing workbook with numeric filters and links to the underlying data tables."""

from atlasio import *
import re, math, zipfile
from openpyxl import Workbook, load_workbook
from openpyxl.styles import Font, PatternFill, Alignment
from openpyxl.formatting.rule import CellIsRule
from openpyxl.utils import get_column_letter as L
from openpyxl.worksheet.dimensions import ColumnDimension
from openpyxl.worksheet.table import Table, TableStyleInfo
from functools import lru_cache

wb = Workbook()
a = wb.active
a.title = "总览"
a.sheet_view.showGridLines = False
navy = "18384F"
blue = "276D9F"
green = "418B7D"
purple = "726BAE"
orange = "BD573F"
white = "FFFFFF"
paper = "F2F6F9"


@lru_cache(None)
def fill(c):
    return PatternFill("solid", fgColor=c)


@lru_cache(None)
def font(c=navy, s=11, b=False):
    return Font(name="Microsoft YaHei", size=s, color=c, bold=b)


def wide(s, j, y, end, value, ink=navy, bg=white, sz=11, b=False):
    if end > j:
        s.merge_cells(start_row=y, end_row=y, start_column=j, end_column=end)
    c = s.cell(y, j, value)
    c.fill = fill(bg)
    c.font = font(ink, sz, b)
    c.alignment = Alignment(vertical="center", wrap_text=True, indent=1)
    return c


for k, w in zip("ABCD", [26, 26, 24, 70]):
    a.column_dimensions[k].width = w
a.sheet_view.zoomScale = 85
wide(
    a,
    1,
    1,
    4,
    "HiMOHub   /   第三阶段第二批     •     跨疾病炎症图谱与多组学证据",
    white,
    navy,
    17,
    True,
)
a.row_dimensions[1].height = 43
wide(
    a,
    1,
    2,
    4,
    "2026 年 12 月 18 日    |    已下载人体公开数据再分析    |    点击下方表名进入明细，点击各表右上角返回",
    white,
    blue,
    11,
)
a.row_dimensions[2].height = 27
info = json.loads(Path("logs/sc_summary.json").read_text())
db = json.loads(Path("logs/db.json").read_text())
items = [
    (
        "质控后供者标识",
        info["donors_pass"],
        "本批去重",
        "按来源内标识统计，含对照和描述组。不同研究无法完全核实个人是否重复。",
    ),
    (
        "细胞及细胞核",
        info["used"],
        "含 4,516 个牙髓细胞",
        "牙髓炎共 2 例及 1 名对照，仅供描述。与第一批共享的病灶细胞为 113,580 个。",
    ),
    (
        "进入定量模型的分组",
        info["modeled"]["jobs"],
        "12 个疾病标签",
        "3 组仅能做混合表达，21 组可按细胞类群区分。输入供者数与每个类群有效人数不同。",
    ),
    (
        "表达检验结果",
        info["DE"],
        "123 个表达模型",
        "供者内按类群汇总。All_captured 是混合细胞。未达到条件的类群保留跳过原因。",
    ),
    (
        "新增 bulk 项目",
        40,
        "累计 105 个项目",
        "64 个新增比较。配对与跨平台样本存在重合，详情见 bulk/README.md。",
    ),
    (
        "新增空间及蛋白结果",
        db["added"]["multi"],
        "14 个比较",
        "SRM 与 LFQ 的效应值单位不同。未按人配对的跨研究证据不能解释为治疗因果。",
    ),
    (
        "新增检测结果",
        db["count"],
        "本批 201 个比较键",
        "含未显著结果。完整明细存于 HiMOHub_atlas.sqlite，本工作簿只选取汇总和候选。",
    ),
    (
        "累计检测结果",
        db["all_rows"],
        "累计 439 个比较键",
        "包含第二阶段、第三阶段第一批及本批。计数单位为特征检验结果。",
    ),
]
for y, r in enumerate(items, 3):
    for j, v in enumerate(r, 1):
        c = wide(
            a,
            j,
            y,
            j,
            v,
            blue if j == 2 else navy,
            paper if y % 2 else white,
            12 if j == 2 else 10,
            j < 3,
        )
        if j == 2:
            c.number_format = "#,##0"
    a.row_dimensions[y].height = 37
wide(
    a,
    1,
    11,
    4,
    "使用提示    |    q 或 fdr 为局部多重检验校正值。空白表示未估计。跨系统表中的 Holm 与 BY 为更严格的校正。",
    white,
    green,
    10,
    True,
)
a.row_dimensions[11].height = 30


def plan(title, source, note, group=blue, filter_fn=None):
    data = list(rows(source + ".tsv"))
    fields = list(data[0])
    data = [r for r in data if filter_fn is None or filter_fn(r)]
    n = len(fields)
    ws = wb.create_sheet(title)
    ws.sheet_properties.tabColor = group
    ws.sheet_view.showGridLines = False
    ws.sheet_view.zoomScale = 82
    pos = len(wb.worksheets) + 10
    a.row_dimensions[pos].height = 25
    link = wide(a, 1, pos, 1, title, blue, paper if pos % 2 else white, 10, True)
    link.hyperlink = "#'" + title + "'!A1"
    a.cell(pos, 2, len(data)).number_format = '#,##0" 条"'
    wide(a, 3, pos, 4, note, navy, paper if pos % 2 else white, 10)
    wide(ws, 1, 1, min(n - 1, 6), title + "   /   " + note, white, group, 10, True)
    ref = wide(ws, min(n, 7), 1, min(n, 7), "返回总览", white, navy, 9, True)
    ref.hyperlink = "#'总览'!A1"
    ws.row_dimensions[1].height = 32
    for j, k in enumerate(fields, 1):
        c = ws.cell(2, j, k)
        c.font = font(white, 10, True)
        c.fill = fill(navy)
        c.alignment = Alignment(vertical="center", indent=1)
        width = max(13, len(k) + 5, min(46, max([len(str(r[k])) for r in data[:75]] + [10]) + 2))
        if k in (
            "job",
            "contrast",
            "tissue",
            "lineage",
            "cell_type",
            "disease",
            "selection",
            "note",
            "group",
            "project",
            "source",
        ):
            width = max(width, 25)
        if k in ("fdr", "q", "bh", "by_fdr", "holm", "holm20", "bh20", "iut_bh", "sign_BH"):
            ws.conditional_formatting.add(
                f"{L(j)}3:{L(j)}{len(data) + 2}",
                CellIsRule(
                    operator="between", formula=["0", "0.04999999999999999"], fill=fill("D9EFEA")
                ),
            )
        ws.column_dimensions[L(j)].width = width
    ws.row_dimensions[2].height = 26
    ws.freeze_panes = "C3"
    ws.auto_filter.ref = f"A2:{L(n)}{len(data) + 2}"
    for i, row in enumerate(data, 3):
        for j, k in enumerate(fields, 1):
            val = row[k]
            if val in ("", "NA"):
                continue
            if k not in (
                "disease_id",
                "disease_ids",
                "system",
                "tag",
                "gene",
                "symbol",
                "feature",
                "file_id",
                "source",
                "project",
                "cell_type",
                "contrast",
                "id",
                "label",
            ) and re.fullmatch(r"[+-]?(?:[0-9]+\.?[0-9]*|\.[0-9]+)(?:[eE][+\-]?\d+)?", val):
                val = int(val) if re.fullmatch(r"-?\d+", val) else float(val)
            c = ws.cell(i, j, val)
            if isinstance(val, str):
                c.data_type = "s"
            if isinstance(val, float):
                c.number_format = "0.00E+00" if 0 < abs(val) < 0.001 else "0.0000"
            if i % 2 == 0:
                c.fill = fill("F4F8FA")
    return len(data)


for nm, src, note in [
    (
        "队列与分组",
        "design",
        "每个分组的选择、协变量及供者门槛。dedup_contribution 受计数顺序影响。",
    ),
    ("类群有效人数", "tests", "n1 为病例或第一组，n0 为参照组。配对研究两列人数相同。"),
    ("细胞状态", "state", "101 基因评分。effect 是带方向的百分位差。"),
    ("细胞组成", "composition", "效应是捕获比例差，单位为百分点。scope 区分大类与原始注释。"),
    ("跨系统检验", "shared", "至少两个系统同向的检验。按 kind 区分候选基因和评分。"),
    ("跨系统来源", "shared_detail", "提供各代表研究的方向、效应、区间及单侧检验。"),
    ("代表研究", "representatives", "先按供者数选择，每个系统在同一类群只保留一个来源。"),
    ("细胞候选", "markers", "101 个候选及另外两个联合显著基因的受检结果。"),
]:
    plan(nm, "analysis/" + src, note)
for nm, src, note in [
    ("组织队列", "contrasts", "64 次新增比较。请结合 unit 和 role 判断统计单位及对照。"),
    ("四病配对设计", "paired_design", "四个病种和后续复核队列的映射。"),
    (
        "四病同向基因",
        "paired_shared_genes",
        "展示联合校正后通过的 1,069 个基因。其余基因见对应 TSV。",
    ),
    ("配对方向", "paired_directions", "逐人检查病灶与未累及组织的评分方向。"),
    ("牙周炎 SLC2A3", "PD_SLC2A3", "病例、治疗、组织与技术平台存在差异，应分开解读。"),
    ("滑膜候选", "synovium_five", "五个候选基因在新增和既有滑膜研究中的表现。"),
    ("组织候选", "markers", "各队列可测的面板及联合候选基因。"),
]:
    plan(
        nm,
        "bulk/" + src,
        note,
        green,
        (lambda x: float(x["iut_bh"]) < 0.05) if nm == "四病同向基因" else None,
    )
for nm, src, note in [
    ("空间及蛋白", "summary", "每次比较的可测特征和显著数，n0 为零时查看配对定义。"),
    ("空间蛋白设计", "contrasts", "模型协变量、分母和原始比较设计。"),
    (
        "唾液联合筛查",
        "saliva_concordance",
        "四项比较的交并检验，所有可比蛋白及相反方向结果均保留。",
    ),
    ("唾液随访", "lfq_sensitivity", "治疗后及基线同一供者的变化方向与敏感性分析。"),
    ("唾液与牙龈", "saliva_vs_gingiva", "来源之间不按人匹配，跨组织和技术仅比较方向。"),
]:
    plan(nm, "multi/" + src, note, purple)
for nm, src, note in [
    ("描述性来源", "geo/descriptive/summary", "仅作描述的单细胞来源，不纳入主要模型。"),
    ("H5AD清点", "inventory/h5ad_review", "含首批、第二批和暂缓原因。"),
    ("GEO单细胞", "geo/geo_projects", "全部登记的 GEO 单细胞、单核及相关项目。"),
    ("组织项目登记", "bulk/registry", "1,131 个登记项目的状态，区分已建模与待复核。"),
]:
    plan(nm, src, note, orange)
a.freeze_panes = "A3"
dest = Path("report/HiMOHub_第三阶段第二批.xlsx")
wb.save(dest)
with zipfile.ZipFile(dest) as f:
    assert not f.testzip()
check = load_workbook(dest, read_only=True, data_only=True)
assert (
    len(check.sheetnames) == 25
    and check["四病同向基因"].max_row == 1071
    and check["总览"]["B10"].value == 5826862
)
js(
    "logs/workbook.json",
    dict(
        status="PASS",
        worksheets=len(check.sheetnames),
        rows=sum(x.max_row - 2 for x in list(check.worksheets)[1:]),
    ),
)
