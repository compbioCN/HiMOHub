"""Build the aggregate-only HiMOHub workbook from completed study atlas tables."""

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
OUT = ROOT / "report" / "HiMOHub_第三阶段.xlsx"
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
    "资源范围": BLUE,
    "单细胞": PURPLE,
    "组织表达": "27786F",
    "质量复核": "985C21",
    "方法": NAVY,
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
    ws.oddFooter.left.text = "HiMOHub   /   第三阶段     &A"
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
            ws.row_dimensions[count + 4].height = min(300, 16 * lines + 5)
    assert count > 0
    ws.auto_filter.ref = f"A4:{col(len(widths))}{count + 4}"
    nav.append((category, name, summary, count))


def get(p):
    return list(read(p)) if (ROOT / p).is_file() else []


def inv(name):
    return get("inventory/" + name + ".tsv")


def groups(data, *keys):
    result = defaultdict(list)
    for r in data:
        result[tuple(r[k] for k in keys)].append(r)
    return sorted(result.items())


def total(rows, key):
    v = [int(r[key]) for r in rows if r.get(key) not in (None, "", "NA")]
    return sum(v) if v else None


def numeric(v):
    return None if v in ("NA", "NaN", "nan", "Inf", "-Inf", "", None) else num(v)


def data_table(section, title, summary, note, fields, rows, freeze=1):
    rows = list(rows)
    if not rows:
        return
    pairs = [k.split(" ", 1) for k in fields.split("|")]
    spec = "|".join(a[1] for a in pairs)
    for k, f in pairs:
        assert any(k in r for r in rows), (title, k)

    def values():
        for r in rows:
            vals = []
            for k, f in pairs:
                v = r.get(k)
                vals.append(numeric(v) if f.count(":") == 2 else v)
            yield vals

    table(section, title, summary, note, spec, values(), freeze)


def export(section, name, detail, note, fields, rows, freeze=1):
    if not rows:
        return
    # Keep any new aggregate column names for later method review.
    seen = {item.split(" ", 1)[0] for item in fields.split("|")}
    extra = [
        k
        for k in rows[0]
        if k not in seen
        and k not in ("donor", "sample_id", "subject", "subject_id", "patient", "donor_id")
    ]
    fields = [x for x in fields.split("|") if x.split(" ", 1)[0] in rows[0]]
    data_table(
        section, name, detail, note, "|".join(fields + [f"{k} {k}:24" for k in extra]), rows, freeze
    )


s = json.loads((ROOT / "inventory/summary.json").read_text())
proj = inv("projects")
bulk = get("bulk/registry.tsv")
contrasts = get("bulk/contrasts.tsv")
assert len(proj) == s["projects"] == len({r["project"] for r in proj})
assert len(bulk) == len({r["project"] for r in bulk})
stage_labels = {
    "inspect_archive_or_R": "解包或核对 R 对象",
    "inspect_other_formats": "复核其他格式",
    "link_gsm_design": "核对 GSM 关联与分组",
    "pending_download": "登记时尚未下齐",
    "recover_design_or_labels": "补齐分组或注释",
    "review_h5ad_labels": "核对 H5AD 标签",
    "secondary_only": "仅含二次使用数据",
    "source_hold": "暂缓",
    "subset_required": "须筛选亚组",
}
for r in proj:
    r["next_step"] = stage_labels.get(r["review_step"], r["review_step"])
sec = "资源范围"
data_table(
    sec,
    "病种覆盖",
    "现有单细胞、单核与表面蛋白项目范围",
    "按登记标签统计。一项研究可以跨病种或兼具两种测量，项目数不能按行累加。复核组用于审查共享来源。分组信息仍需与原文比对。",
    "disease_id 编码:14|system 系统:22|disease 疾病:33|projects 来源项目:14:n|rna_projects RNA 项目:15:n|cite_projects CITE 项目:14:n|screened_projects 有初筛文件的项目:19:n|review_blocks 复核组:13:n|n_files_in_projects 项目内文件:15:n|n_sample_donor_projects 有标本供者线索:18:n|n_h5_donor_projects 有细胞分组供者线索:21:n|h5ad_label_projects H5AD 标签复核项目:22:n|n_gsm_donor_matrix_projects 有 GSM 供者及矩阵线索:25:n",
    inv("disease_coverage"),
    3,
)
data_table(
    sec,
    "项目索引",
    "按来源编号去重的项目和文件",
    "初筛步骤反映原始目录的检查顺序。单细胞分析是否完成请查看队列流程。标本表、HCA 登记和细胞分组的供者编码可能重叠，不能相加。",
    "project 来源项目:48|diseases 登记疾病:32|next_step 初筛步骤:25|source 来源:20|modalities 检测标签:39|n_files 文件:12:n|n_result 结果文件:14:n|n_annotation 注释:12:n|n_screened_result 初筛结果:15:n|n_h5ad H5AD:12:n|n_10x 10x H5:13:n|n_loom Loom:12:n|n_mtx MTX:12:n|n_mtx_ok 初筛且维度匹配 MTX:21:n|n_gsm GSM:11:n|n_gsm_with_matrix 有矩阵 GSM:16:n|n_with_gsm_and_donor_matrix 有矩阵及供者编码 GSM:25:n|n_sample_donor_keys 标本表供者编码:18:n|n_group_donor_keys 细胞分组供者编码:21:n|n_hca_donor_codes HCA 供者编码:18:n|n_secondary 二次使用:15:n|n_subset 亚组待查:15:n|n_deferred 待下载:12:n|block_id 来源组:35|source_registry_flags 一期风险标签:42|title 项目标题:72|study_url 来源网址:66",
    proj,
)
data_table(
    sec,
    "元数据覆盖",
    "按单位统计标本、临床字段与细胞分组",
    "每行是一个项目的一种记录单位。cell_group 含原始汇总分组和二次使用，不能与 GSM、标本或测量记录累加。供者仅为项目内候选编码，字段缺失可能由解析不全引起。",
    "project 来源项目:48|unit 记录单位:23|n_records 记录数:14:n|distinct_samples 标本编码:14:n|n_with_candidate_donor 有供者键的记录:18:n|distinct_donor_keys 供者键数:14:n|n_with_group_label 组别:12:n|n_with_tissue 组织:12:n|n_with_age 年龄:12:n|n_with_sex 性别:12:n|n_with_visit 访视:12:n|n_with_treatment 治疗:12:n|n_with_response 应答:12:n|n_cells_as_recorded 原分组观测行:17:n",
    inv("observation_coverage"),
    2,
)
data_table(
    sec,
    "病例对照线索",
    "GEO 项目内同组织病例与健康标签",
    "仅使用原始分组标签。GSM 可能代表单个细胞或多样本混池。文件名需精确包含 GSM 号才计入矩阵关联。独立性和可比性仍待复核。",
    "project 项目:26|disease_id 疾病编码:15|tissue 组织:24|case_gsm 病例 GSM:15:n|control_gsm 对照 GSM:15:n|case_codes 病例供者码:16:n|control_codes 对照供者码:16:n|shared_codes 跨组供者码:16:n|rows_without_code 无供者码:14:n|case_gsm_with_matrix 关联矩阵病例 GSM:22:n|control_gsm_with_matrix 关联矩阵对照 GSM:22:n|risk 风险标签:40",
    inv("geo_contrast_leads"),
)
data_table(
    sec,
    "来源重叠",
    "共享项目、论文及样本信息复核",
    "沿用第一阶段的保守分组。组内有来源重叠风险。单细胞项目数小于全部项目数时，同组含其他检测项目。未发现链接也不能证明独立性。",
    "block_id 来源组:37|n_sc_projects 本表项目:15:n|n_all_projects 全部项目:15:n|disease_ids 相关疾病编码:32|projects 本表成员:85",
    inv("overlap_review"),
)
h5 = index(inv("files"), "file_id")
checks = inv("h5ad_check")
data_table(
    sec,
    "H5AD 核查",
    "计数层抽查、结构和来源标注",
    "未压缩 H5AD 的整数样结果仅来自有限窗口，不能单凭它认定原始计数。外层 gzip 沿用一期结构信息。作者注释与疾病编码仍需复核。总行数含二次使用和未通过筛选的记录。",
    "projects 项目:48|name 文件:45|disposition 一期处置:21|scale_review 预览标记:24|layer 预览层:19|suspension_terms 标本形态词典:25|assay_terms 检测方式词典:27|matrix_columns_or_rows 观测行:14:n|primary_rows 原始来源标记行:19:n|n_vars 特征:14:n|h5_donor_codes 供者码:14:n|h5_sample_codes 标本码:14:n|h5_disease_labels 疾病标签:14:n|h5_cell_labels 细胞标签:14:n|h5_condition_field 疾病字段:23|h5_donor_field 供者字段:22|h5_label_field 细胞类型字段:22|file_id 文件索引:69",
    [{**h5[i["file_id"]], **i} for i in checks],
)
data_table(
    sec,
    "表面蛋白项目",
    "CITE-seq 或 AbSeq 标签与 RNA 文件核对",
    "按登记标签列出。存在表面蛋白标签的项目仍须验证抗体、条形码顺序与样本身份。只有 H5 里有对应特征时才在显式抗体文件列计数。",
    "project 项目:26|diseases 疾病:28|n_rna 同列单细胞 RNA:19:n|n_result 结果文件:14:n|n_adt_h5 显式抗体 H5 文件:22:n|n_gsm GSM:12:n|title 标题:75|study_url 来源:62",
    inv("cite_projects"),
)
sec = "单细胞"
jobs = []
qcs = []
labels = []
for p in sorted((ROOT / "analysis").glob("*/summary.tsv")):
    if not p.stat().st_size:
        continue
    (item,) = get(p)
    j = item["job"]
    obs = get(p.parent / "qc.tsv")
    cells = get(p.parent / "cell_types.tsv")
    assert (
        sum(int(v["kept"]) for v in obs) == int(item["kept"]) == sum(int(v["kept"]) for v in cells)
    ), j
    item["n_kept100"] = sum(int(v["kept"]) >= 100 for v in obs)
    item["rate"] = int(item["kept"]) / int(item["eligible"])
    jobs.append(item)
    for (arm,), rs in groups(obs, "arm"):
        qcs.append(
            dict(
                job=j,
                arm=arm,
                n=len(rs),
                n100=sum(int(v["kept"]) >= 100 for v in rs),
                **{
                    k: total(rs, k)
                    for k in [
                        "eligible",
                        "after_doublet",
                        "low_umi",
                        "low_genes",
                        "high_mito",
                        "kept",
                    ]
                },
            )
        )
    for (lineage, cell, arm), rs in groups(cells, "lineage", "cell_type", "arm"):
        labels.append(
            dict(
                job=j,
                lineage=lineage,
                cell=cell,
                arm=arm,
                before=total(rs, "before"),
                kept=total(rs, "kept"),
                n=sum(int(r["kept"]) > 0 for r in rs),
            )
        )
data_table(
    sec,
    "队列流程",
    "从文件观测行到符合条件的细胞或细胞核",
    "同一文件可拆分疾病对比，原始行和供者数不能跨行相加。候选按组织、分组及队列限定。留存率以候选为分母。达到 100 的人数仅通过供者总量初筛，单类群的拟合人数另列。",
    "job 子集:22|case_label 病例标签:37|tissue 组织:28|suspension 形态:18|source_rows 原始行:15:n|primary 主来源行:16:n|eligible 候选行:14:n|after_doublet 双细胞筛选后:18:n|kept 通过质控:16:n|rate 留存率:13:p|donors 候选供者:14:n|n_kept100 留存至少 100 的供者:22:n|genes 基因:13:n|mt_genes 线粒体基因:15:n|cell_labels 原始标签:14:n|lineages 统一大类:14:n|selection 选择条件:24|adjust 协变量:29|layer 计数层:15|source 来源项目:51|file_id 文件索引:69|sha256 输入文件 SHA-256:69",
    jobs,
)
data_table(
    sec,
    "分组质控",
    "按队列和分组汇总",
    "同一细胞可同时触发多条过滤标准。低计数、低特征、高线粒体列不能相加。线粒体缺失时保留空白。每位供者可在多个组织或访视重复出现。",
    "job 子集:22|arm 组别:16|n 质控前供者:17:n|n100 留存至少 100 的供者:22:n|eligible 候选:13:n|after_doublet 双细胞筛选后:18:n|low_umi 低计数:14:n|low_genes 低特征数:15:n|high_mito 高线粒体:15:n|kept 质控留存:15:n",
    qcs,
)
data_table(
    sec,
    "细胞类型映射",
    "作者标签与统一细胞大类",
    "按病例与对照汇总。供者数为该标签有留存记录的人数。不同标签可来自同一人。筛选前一栏采用细胞标签表的 before 列。",
    "job 子集:21|lineage 大类:24|cell 原作者标签:63|arm 分组:17|before 筛选前:15:n|kept 筛选后:15:n|n 有留存的供者:18:n",
    labels,
    2,
)
ss = (
    json.loads((ROOT / "logs/sc_summary.json").read_text())
    if (ROOT / "logs/sc_summary.json").exists()
    else {}
)
for nm, label, desc, note, spec in [
    (
        "summary",
        "供者与细胞",
        "进入供者层分析的组别规模",
        "供者和细胞的分母不同。CD_sigmoid 和 UC_sigmoid 共用 6 名对照供者。疾病子集不能累加为全库供者数。",
        "job 子集:23|tissue 组织:27|case_label 病例标签:36|case_input 病例初始供者:18:n|case_pass 病例保留供者:18:n|case_cells 病例细胞或核:18:n|control_input 对照初始供者:18:n|control_pass 对照保留供者:18:n|control_cells 对照细胞或核:18:n",
    ),
    (
        "annotation_map",
        "统一标签",
        "统一大类下的原始细胞标签",
        "相同名称按照当前规则归并。来源作者的注释粒度不同，不能把各子集都视为同一分辨率。",
        "lineage 统一大类:32|cell_type 原始细胞标签:82|cells 细胞或核:19:n",
    ),
    (
        "composition",
        "细胞组成",
        "以供者为单位的组间占比差异",
        "占比单位为百分数，差值为百分点。病例减对照。均值为分组观测值，回归效应还可能调整协变量。broad 为大类，fine 为细分标签。失败及未检验项保留原因。",
        "job 子集:24|scope 层级:14|lineage 大类:21|cell_type 细胞标签:51|n1 病例供者:14:n|n0 对照供者:14:n|mean1 病例均值:15:d|mean0 对照均值:15:d|effect 差值:14:d|se 标准误:14:d|lo 95% 下限:14:d|hi 95% 上限:14:d|p P 值:14:q|fdr BH 校正:14:q|adjust 协变量:31|status 检验状态:28",
    ),
    (
        "tests",
        "伪汇总检验",
        "按供者和细胞大类聚合 RNA 计数",
        "每行为一个子集和大类。基因在对应检验内做 BH 校正。PD_gum_v3、RA_blood_depth 为敏感性分析。供者数和可用细胞数随细胞大类变化。",
        "job 子集:24|lineage 大类:22|status 检验状态:28|n1 病例供者:15:n|n0 对照供者:15:n|cells1 病例细胞或核:18:n|cells0 对照细胞或核:18:n|n_test 检验特征:14:n|n_up 上调:12:n|n_down 下调:12:n|adjust 协变量:32",
    ),
    (
        "state",
        "细胞状态评分",
        "按供者伪汇总后测量 101 个候选的方向性表达评分",
        "事后探索。每个细胞大类以本组所有供者总计数大于零且映射唯一的基因为排名范围，101 个冻结基因至少覆盖 70%。有向百分位评分的 HC3 效应为病例减对照。对全部有效主比较共同做 BH 校正。",
        "job 子集:24|lineage 大类:22|n1 病例供者:14:n|n0 对照供者:14:n|n_genes 排名范围基因数:19:n|n_found 覆盖候选:14:n|effect 评分差:14:d|se 标准误:14:d|lo 95% 下限:14:d|hi 95% 上限:14:d|p P 值:14:q|fdr BH 校正:14:q|status 状态:30",
    ),
    (
        "markers",
        "细胞内候选",
        "候选在同一细胞大类内的表达差异",
        "按人汇总后比较病例与对照，效应为 log₂ 表达差。仅含被检验的候选。缺少记录不能作为无效应的证据。PD_gum_v3、RA_blood_depth 仅作敏感性检查。",
        "job 子集:24|lineage 大类:22|symbol 基因:17|effect 效应:14:d|se 标准误:14:d|lo 95% 下限:14:d|hi 95% 上限:14:d|p P 值:14:q|fdr BH 校正:14:q|n1 病例供者:14:n|n0 对照供者:14:n|cells1 病例细胞或核:18:n|cells0 对照细胞或核:18:n|avg_expr 平均表达:16:d|feature 特征编号:28",
    ),
]:
    data_table(
        sec,
        label,
        desc,
        note,
        spec,
        get("analysis/" + nm + ".tsv"),
        2 if nm in ("markers", "composition", "tests", "state") else 1,
    )
sec = "组织表达"
status_label = {
    "assay_review": "核对检测类型",
    "design_review": "核对研究设计",
    "discovery_cohort_modeled": "已分析 · 第二阶段",
    "study_atlas_modeled": "已分析 · 第三阶段",
    "platform_review": "核对芯片平台",
    "pooling_review": "混池待审",
    "population_review": "核对研究人群",
    "resolve_matrix": "定位表达矩阵",
    "review_scale": "核对表达量纲",
    "sample_review": "核对样本标签",
    "shared_source": "核对共享来源",
    "species_review": "复核物种",
    "targeted_review": "靶向面板待审",
}
for r in bulk:
    r["stage"] = status_label.get(r["status"], r["status"])
bulk_counts = Counter(r["status"] for r in bulk)
table(
    sec,
    "Bulk 状态",
    "所有登记项目当前处置",
    "各项目按现阶段主状态归为一类。未分析项目保留核对线索。多个比较可来自同一研究，各组不具备自动独立性。",
    "当前处置:32|项目数:20:n|占比:20:p|步骤编码:40",
    ([status_label.get(k, k), n, n / len(bulk), k] for k, n in bulk_counts.most_common()),
)
data_table(
    sec,
    "Bulk 注册表",
    "已纳入和待复核项目",
    "按原项目编号保留风险标记、处理进度、比较和矩阵线索。在注册库内逐项归类并不能保证每个项目均有可分析的结果。",
    "project 来源项目:42|stage 当前处置:26|reason 理由与依据:59|modality 登记类型:34|disease_ids 疾病编码:24|n_contrasts 比较数:12:n|n_files 文件数:12:n|n_leads 线索数:12:n|alignment 标签覆盖:31|block_id 共享来源组:34|platforms 平台:30|sample_risks 样本风险:46|source_registry_flags 一期风险:46",
    bulk,
)
data_table(
    sec,
    "Bulk 新增比较",
    "新增研究的表达比较与候选评分",
    "按表中第一组减第二组。评分比较使用冻结候选中可覆盖的基因，效应为百分位点。相同来源组和共用对照需谨慎解读。",
    "contrast 比较:42|project 项目:24|disease 疾病:30|tissue 组织:30|group1 第一组:21|group0 第二组:21|n1 第一组数:14:n|n0 第二组数:14:n|unit 单位:12|n_test 检验数:14:n|n_mapped 映射数:14:n|n_up 上调:12:n|n_down 下调:12:n|n_panel 覆盖候选:14:n|score 评分差:14:d|se 标准误:14:d|lo 95% 下限:14:d|hi 95% 上限:14:d|p P 值:14:q|q 校正值:14:q|flags 标记:12:n|platform 平台:18|role 用途:29|block_id 来源组:32|transform 转换:23|covariates 协变量:22|notes 备注:65",
    contrasts,
)
data_table(
    sec,
    "Bulk 候选",
    "新增比较中受检候选的基因效应",
    "效应为第一组减第二组的 log₂ 表达差，代表标本混合信号。基因检验按每个比较内全部受检特征校正。",
    "contrast 比较:41|symbol 基因:18|effect 效应:14:d|se 标准误:14:d|lo 95% 下限:14:d|hi 95% 上限:14:d|p P 值:14:q|fdr BH 校正:14:q|avg_expr 平均表达:15:d|feature 特征标识:28",
    get("bulk/markers.tsv"),
    2,
)
data_table(
    "质量复核",
    "多组学",
    "甲基化、蛋白和空间数据补充证据",
    "各组学的观察单位、阈值、空间层级及原始证据以 multi/README.md 为准。不能将不同来源的组间结果当作同一人直接配对。",
    "modality 组学:30|disease_id 疾病编码:15|contrast 比较:48|n1 第一组:13:n|n0 第二组:13:n|n_tests 检验数:13:n|n_BH05 校正后显著:17:n|n_genes 基因数:13:n",
    get("multi/summary.tsv"),
)
table(
    "方法",
    "分析说明",
    "分析单位、筛选标准与复跑入口",
    "本工作簿仅汇总研究和分组统计。项目内部目录中的个体级样本文件不随工作簿展示。",
    "内容:23|解读:90|本地相对路径:40",
    [
        [
            "来源",
            "单细胞、单核与 CITE 项目有重叠。题名不一定包含完整技术标签。",
            "inventory/README.md",
        ],
        [
            "逐细胞质控",
            "计数至少 500，检测特征至少 200。线粒体阈值为细胞 20%、细胞核 5%。无可用线粒体注释时该指标留空。",
            "scripts/criteria.md",
        ],
        [
            "伪汇总",
            "每人至少 100 个细胞或核。每人每类至少 20 个细胞或核且总计数至少 10,000。两组各至少 3 人，残差自由度至少为 3。",
            "analysis/tests.tsv",
        ],
        [
            "测量范围",
            "构成分析和细胞内表达分析回答不同问题。CD_sigmoid、UC_sigmoid 共用对照。PD_gum_v3、RA_blood_depth 是敏感性分析。",
            "analysis/composition.tsv",
        ],
        [
            "项目内去重",
            "供者键仅在来源内识别。同一来源的病例分组和不同技术可重复使用供者。ASCVD_cortex 为脑组织共病探索。",
            "logs/sc_summary.json",
        ],
        [
            "组织与血液",
            "新增比较使用冻结的评分。两组独立性、技术平台和疾病对照需结合原记录判断。",
            "bulk/README.md",
        ],
        ["多组学", "先看实际测量指标和分析单位，再核对是否来自相同标本。", "multi/README.md"],
    ],
)
setup(home, NAVY)
for i, n in enumerate((9, 18, 25, 16, 23, 20, 22, 21), 1):
    home.column_dimensions[col(i)].width = n
strip(home, 1, 1, 8, "HiMOHub     /     第三阶段分析与质控", NAVY, WHITE, True, 20)
strip(
    home,
    2,
    1,
    8,
    "单细胞与单核表达图谱     ·     2026 年 12 月 18 日     ·     组织转录组扩展与多组学证据     ·     内部研究快照",
    BLUE,
    WHITE,
    False,
    11,
)
home.row_dimensions[1].height = 48
home.row_dimensions[2].height = 27
home.row_dimensions[3].height = 7
for i, (v, label, c, fg) in enumerate(
    [
        (len(proj), "单细胞相关来源项目", "EAF3FA", BLUE),
        (len(jobs), "细胞分析子集", "F0EDF9", PURPLE),
        (ss.get("donors_pass"), "通过数量筛选的来源内供者键", "E6F4F0", "21685C"),
        (ss.get("cells_after_donor_filter"), "供者筛选后细胞与核", "FFF1DD", "95561E"),
    ]
):
    strip(
        home,
        4,
        1 + 2 * i,
        2 + 2 * i,
        format(v, ",") if v is not None else "待核对",
        c,
        fg,
        True,
        18,
        "center",
    )
    strip(home, 5, 1 + 2 * i, 2 + 2 * i, label, c, DARK, False, 10, "center")
home.row_dimensions[4].height = 35
home.row_dimensions[5].height = 23
for i, (name, note) in enumerate(
    [
        (
            "项目索引",
            f"范围覆盖 {s['systems']} 个系统、{s['diseases']} 个病种。{s['sc_projects']} 个 RNA 项目与 {s['cite_projects']} 个表面蛋白项目有 {s['combined']} 个重合。",
        ),
        (
            "队列流程",
            "同一表达矩阵可用于多个疾病比较。首页按来源内供者键去重，逐队列观察行不能直接相加。",
        ),
        (
            "伪汇总检验",
            "按人和细胞大类分析表达。构成变化请另查细胞组成。未通过门槛的分组保留原因。",
        ),
        (
            "Bulk 状态",
            f"组织与血液登记 {len(bulk):,} 个项目。第二阶段已分析 {bulk_counts['discovery_cohort_modeled']} 个，本阶段新增 {bulk_counts['study_atlas_modeled']} 个，含 {len(contrasts)} 项新增比较。",
        ),
    ],
    7,
):
    strip(home, i, 1, 2, (name, name) if name in wb.sheetnames else name, PALE, BLUE, True, 11)
    strip(home, i, 3, 8, note, PALE, DARK, False, 11, wrap=True)
    home.row_dimensions[i].height = 28
home.row_dimensions[11].height = 8
for start, end, label in [
    (1, 1, "序号"),
    (2, 2, "分区"),
    (3, 3, "打开工作表"),
    (4, 4, "行数"),
    (5, 8, "内容"),
]:
    strip(home, 12, start, end, label, NAVY, WHITE, True, 11)
home.row_dimensions[12].height = 25
for i, (section, title, what, n) in enumerate(nav, 1):
    r = 12 + i
    bg = WHITE if i % 2 else PALE
    paint(home.cell(r, 1), f"{i:02d}", bg, DARK, False, 10, "center")
    paint(home.cell(r, 2), section, CATEGORIES[section], WHITE, True, 10, "center")
    paint(home.cell(r, 3), (title, title), bg, BLUE, True, 11)
    paint(home.cell(r, 4), n, bg, NAVY, True, 11, "center").number_format = INT
    strip(home, r, 5, 8, what, bg, DARK, False, 10, wrap=True)
    home.row_dimensions[r].height = 26
home.freeze_panes = "A3"
home.page_setup.fitToHeight = 1
wb.properties.title = "HiMOHub 第三阶段"
wb.properties.creator = "HiMOHub"
OUT.parent.mkdir(exist_ok=True)
temp = OUT.with_suffix(".tmp.xlsx")
wb.save(temp)
with ZipFile(temp) as z:
    assert z.testzip() is None
check = load_workbook(temp, read_only=False)
assert check.sheetnames == ["首页"] + [r[1] for r in nav]
for i, (_, name, _, n) in enumerate(nav, 1):
    sheet = check[name]
    assert check["首页"].cell(12 + i, 3).hyperlink.location == f"'{name}'!A1"
    assert sheet["A1"].hyperlink.location == "'首页'!A1"
    assert sheet.max_row == n + 4 and sheet.freeze_panes
    assert sheet.auto_filter.ref == f"A4:{col(sheet.max_column)}{n + 4}"
    assert all(c.data_type != "f" for c in sheet._cells.values())
check.close()
temp.replace(OUT)
print(f"已核对 {len(nav) + 1} 张工作表，含 {sum(t[-1] for t in nav):,} 行聚合记录。")
