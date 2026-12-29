"""Generate the program transfer Chinese analytical workbook from the current TSVs. No data refit."""

from pathlib import Path
from io import BytesIO
import csv, math, re, unicodedata
from functools import lru_cache
from openpyxl import Workbook, load_workbook
from openpyxl.worksheet.hyperlink import Hyperlink
from openpyxl.utils import get_column_letter as col
from openpyxl.styles import Alignment, PatternFill, Font
from openpyxl.comments import Comment

ROOT = Path(__file__).resolve().parents[1]
OUTPUT = ROOT / "report" / "program_transfer.xlsx"
# Group, sheet, file, reading guide. Only aggregate data are exposed.
sections = {
    "atlas": ("图谱", "276D9F"),
    "reference": ("参照", "60A897"),
    "skin": ("皮肤", "726BAE"),
    "epithelium": ("回肠", "E05F48"),
}
specs = {
    "atlas": [
        (
            "NMF程序",
            "programs",
            "IR 来自回肠参照。IM 和 BM 分别在回肠与血液中合并病例及参照训练。top30 列出各程序权重最高的基因。",
        ),
        (
            "程序注释",
            "annotations",
            "先查前三个基因和既往基因集重叠。flag 提示可能混有上皮信号，功能含义仍需核实。",
        ),
        (
            "供者拆分",
            "disjoint",
            "将回肠参照随机分为互斥两组，分别训练参照模型和混合模型。matched 为两组均支持匹配的次数。",
        ),
        (
            "跨组织复现",
            "recurrence",
            "检验至少两个器官组中同方向变化。healthy_q 仅用明示健康对照，holdout_q 另行排除两项训练研究。",
        ),
        (
            "供者模型效应",
            "effects",
            "beta 为病例相对参照的程序评分差，单位为百分位点。先看 scope，再结合 reference_class 和置信区间解读。",
        ),
        (
            "程序配对复现",
            "pair_recurrence",
            "q 检验跨器官相关方向的一致性。exclusive_q 剔除共有基因，delta_q 单独检验病例与参照间的相关性差异。",
        ),
        (
            "谱系间相关",
            "pairs",
            "同一供者内 T 细胞与单核及巨噬细胞程序的偏相关。即使校正组别后仍有关联，也不能据此推断直接细胞通讯。",
        ),
        (
            "配对稳健性",
            "robust_pairs",
            "剔除两程序共有基因再估计偏相关。rank_cor 使用排名，min_loo 和 max_loo 反映逐一删除供者后的变化。",
        ),
        (
            "逐一排除器官",
            "omit_organ",
            "omit 为 none 时使用全部可用研究，其他行排除指定器官组。在相同排除条件内分别校正多重检验。",
        ),
        (
            "回肠三状态",
            "ileum_states",
            "A 与 B 分别对参照、同病无炎症和炎症组织进行两两比较。两组同属 IBDverse，按供者去重。",
        ),
        (
            "组织芯片验证",
            "ileum",
            "low 和 high 在 GSE112366 为回肠 SES-CD 等于零及大于零，在 GSE75214 为非活动及活动。两项来源按各自定义比较。",
        ),
        (
            "两队列同向性",
            "ileum_joint",
            "仅两个队列同向时取较大的 P 值，否则按 1 处理。检验单位是程序和比较的组合。",
        ),
        (
            "DUOX2敏感性",
            "duox2_check",
            "比较完整程序、DUOX2 单基因、去除该基因、程序特有基因及追加 DUOX2 调整后的估计。",
        ),
        (
            "模型准入",
            "eligibility",
            "低检出、基因映射不足或模型不稳定的组合未纳入效应表。status 为 ok 表示通过筛选。",
        ),
    ],
    "reference": [
        (
            "对照来源",
            "sc_studies",
            "main 为 1 的比较组成主分析。union_n1 和 union_n0 分别为至少进入一个谱系模型的病例和参照供者。",
        ),
        (
            "单细胞主模型",
            "sc_models",
            "按 id 连接程序效应。n1 与 n0 是该谱系中可用的供者数，细胞比例模型另见 fraction_n1 和 fraction_n0。",
        ),
        (
            "原始分组",
            "source_labels",
            "逐个字段列出供者计数。field 不同的行常来自同一批供者，切勿累加。",
        ),
        (
            "溯源论文",
            "cross_studies",
            "从 H5AD 引文和 GEO 项目表提取。不同 DOI 可能来自同一研究计划，跨项目仍需核对供者。",
        ),
        (
            "重复供者",
            "overlap",
            "IBDverse 两份发布记录共享供者。先限 primary_data，再限回肠，两组供者才无重合。",
        ),
        (
            "Bulk对照",
            "bulk_models",
            "核查 group0 与原始样本标签的一致性。n1 和 n0 按 unit 计数，样本复用见 reference_samples_reused。",
        ),
        (
            "对照覆盖",
            "coverage",
            "按疾病汇总有模型的比较。bulk_explicit_blocks 按复用区组去重，sc_explicit 按谱系模型计数。",
        ),
    ],
    "skin": [
        (
            "皮肤样本",
            "summary",
            "按队列和疾病分列。n_people 为该队列中可识别的人数，同一患者可能出现在皮肤及血液两份数据中。",
        ),
        (
            "皮肤程序",
            "programs",
            "银屑病皮肤程序。panel 为基因集，稳定性和重采样的一致性用于评估程序对数据扰动的敏感度。",
        ),
        (
            "治疗与安慰剂",
            "controlled",
            "GSE201827 第 84 天。dL、dN 分别为病灶和非病灶相对基线的变化。effect 为治疗臂减去安慰剂臂。",
        ),
        (
            "参照切换",
            "reference_switch",
            "治疗后病灶评分已不高于自身基线非病灶，却高于健康中位数或同期非病灶。fraction 为符合该条件者比例。",
        ),
        (
            "非病灶变化",
            "reference_ratio",
            "SK1 程序经安慰剂校正的非病灶变化与病灶变化之比。区间由患者重采样获得。",
        ),
        (
            "皮肤应答",
            "response",
            "分开查看基线应答组差异和治疗后的变化。按治疗臂调整后，效应可与原始均值差不同。",
        ),
        (
            "置换检验",
            "permutation",
            "重新分配治疗组标签计算置换 P 值，p_bonf 对程序与部位比较作 Bonferroni 校正。",
        ),
        (
            "基因集敏感性",
            "sensitivity",
            "用不同基因集重复皮肤比较。这里 n1 和 n2 为两个数据集中可用的基因数。",
        ),
        (
            "皮肤与血液",
            "secondary",
            "SK1 在不同数据处理方法下的变化。full_log 与基因排名使用不同单位，应比较方向和区间。",
        ),
        (
            "皮肤全部比较",
            "effects",
            "family 区分训练、基线、随访和应答等比较。包含前述同名分析，解读时避免重复计数。",
        ),
    ],
    "epithelium": [
        (
            "上皮ROBO2",
            "sc_effects",
            "同一 IBDverse 计划中的两个回肠子集。以供者为单位拟合 log₂(1 + CPM)，校正年龄和性别。",
        ),
        (
            "分解与构成",
            "decomposition",
            "在 CPM 尺度将总差分为亚型 UMI 权重变化、亚型内表达率变化和未分解部分。效应未经回归调整。",
        ),
        (
            "按细胞数分解",
            "cell_mix",
            "检查改用细胞份额后结论是否一致。cell_share 表示亚型细胞数占比，与 UMI 份额口径不同。",
        ),
        (
            "回肠稳健性",
            "sc_sensitivity",
            "对测序深度、细胞数量和技术批次等因素开展敏感性分析。分层后可用供者数可能减少。",
        ),
        (
            "儿童子集",
            "pediatric",
            "供者数少且病例与参照年龄分布不平衡。请同时看年龄范围、调整方式和留一法结果。",
        ),
        (
            "组织与临床",
            "clinical",
            "按 dataset、probe、test 和 scale 读取。探针及其平均值属于同一批供者，不能视为独立队列。",
        ),
        (
            "回肠受累亚组",
            "clinical_ileal",
            "GSE112366 中限定回肠受累的病例，检查纳入纯结肠受累病例是否影响结果。",
        ),
        (
            "血清蛋白信号",
            "serum",
            "SomaScan 的 ROBO2 适配体信号取 log₂。按 group1 相对 group0 解读，血清信号无法定位组织来源。",
        ),
    ],
}
guide = [
    ("设计", "n1，n0", "病例和参照的实际分析单位。按单细胞谱系或临床比较分别统计，不宜跨行累加。"),
    (
        "设计",
        "explicit_healthy",
        "原始来源明确标注健康。可能局限于取材部位或特定临床条件，仍需按项目核实。",
    ),
    (
        "设计",
        "source_normal，source_control",
        "原始来源仅标注正常或对照。需结合组织、疾病、采样方式和病史解释。",
    ),
    (
        "设计",
        "mixed_symptomatic，surgical_tissue",
        "前者含有症状者，后者来自外科切除组织。均应与明确健康参照分开。",
    ),
    (
        "设计",
        "non_target，local_nonlesion",
        "仅排除目标疾病，或来自非病灶和邻近区域。局部参照与健康供者回答不同问题。",
    ),
    (
        "统计",
        "p，q",
        "p 为原始检验的 P 值，q 为相应检验族内多重校正结果。绿色底纹标记小于 0.05 的校正值，不代表因果关系。",
    ),
    (
        "统计",
        "lo / hi，low / high",
        "置信区间下限与上限。与效应量单位一致，方向取决于该表对组别的定义。",
    ),
    (
        "统计",
        "loo_min，loo_max",
        "逐次删去一名分析对象后，估计效应的最小值和最大值。跨零表示部分结果依赖个别观察。",
    ),
    (
        "图谱",
        "scope",
        "discovery 是训练来源，external 是未用于本程序训练的比较，same_study_subset 是同一计划的不同供者子集，activity 为同病活动度比较。",
    ),
    (
        "图谱",
        "IR，IM，BM",
        "分别为回肠参照、回肠混合、血液混合的 NMF 程序。参考程序的存在本身不能确定疾病相关性。",
    ),
    (
        "图谱",
        "beta，adj_beta",
        "主模型估计的程序评分差与额外校正测序深度和细胞占比后的评分差。log_beta 使用另一表达尺度。",
    ),
    ("图谱", "support", "达到名义阈值且方向一致的比较名称。跨器官复现以相应 q 值判定。"),
    (
        "图谱",
        "novel_q，healthy_q",
        "分别检验剔除既有基因集成员、仅保留明示健康参照后是否仍有跨器官复现证据。",
    ),
    (
        "图谱",
        "cor，adjusted_cor，exclusive_cor",
        "校正诊断和模型协变量的偏相关、进一步校正深度与比例后的相关、再去除共有基因后的相关。",
    ),
    (
        "图谱",
        "meta_z，delta_q",
        "病例与参照各自的相关系数经 Fisher 变换后计算组间差异。合并估计仅用于探索。",
    ),
    ("皮肤", "L，N，H，B", "分别为病灶、同病非病灶、健康参照和血液。后缀 0 表示基线，t 表示随访。"),
    (
        "皮肤",
        "PSO，AD，R，NR",
        "银屑病、特应性皮炎、应答者和未应答者。source 为队列编号，纯数字通常对应 GEO 的 GSE 编号。",
    ),
    (
        "皮肤",
        "paired，Welch，arm_HC3",
        "分别为配对差检验、两独立组 Welch 检验和按治疗臂调整的稳健回归。配对结果中 n_1 为配对数。",
    ),
    (
        "回肠",
        "A，B",
        "A 来自 CD_ileum，B 来自 CD_ibdverse 与 CD_activity。两者按原始标记筛选后供者无重合，均属 IBDverse。",
    ),
    (
        "回肠",
        "normal，uninflamed，inflamed",
        "源标注正常、克罗恩病无炎症组织和克罗恩病炎症组织。三者分别保留。",
    ),
    (
        "回肠",
        "total，mix，rate，unresolved",
        "总量差等于亚型构成、亚型内表达率及尚未分解部分之和。构成项受所用权重定义影响。",
    ),
]
NAVY = "163552"
INK = "203E52"
MUTED = "485F72"
BLUE = "276D9F"
WHITE = "FFFFFF"
PALE = "EDF4F8"
TEAL = "246653"
MINT = "DFF2EB"
NUMBER = re.compile(r"-?(?:0|[1-9]\d*)(?:\.\d+)?(?:[eE][+-]?\d+)?$")
IDENTIFIERS = {
    "id",
    "idx",
    "project",
    "file_id",
    "disease_id",
    "block",
    "source",
    "tissue",
    "program",
    "pmid",
    "source_id",
    "pair",
    "dataset",
    "probe",
    "group0",
    "group1",
    "arm",
    "organ",
    "lineage",
    "model",
    "ranks",
    "contrast",
    "train_job",
    "scale",
    "test",
    "doi",
    "scope",
}
HINTS = {k: meaning for module, labels, meaning in guide for k in re.split(r"，| / ", labels)}
HINTS.update(
    {
        "reference_class": "按原始标签和取材背景区分参照类型。具体说明见读表说明。",
        "lineage": "用于合并供者表达谱的细胞谱系。",
        "n_shared": "两个程序的共有基因数。",
        "q": "相应检验族内校正结果。绿色底纹标识小于 0.05 的数值。",
        "test": "不同组别比较或统计模型定义。",
        "high": "区间上限",
        "low": "区间下限",
        "lo": "区间下限",
        "hi": "区间上限",
    }
)


def size(text):
    return sum(2 if unicodedata.east_asian_width(k) in ("W", "F") else 1 for k in str(text))


def shade(color, fraction=0.90):
    return "".join(
        f"{round((1 - fraction) * int(color[k : k + 2], 16) + fraction * 255):02X}"
        for k in (0, 2, 4)
    )


@lru_cache(None)
def font(color=INK, bold=False, pt=10, under=False):
    return Font(
        name="Microsoft YaHei",
        size=pt,
        color=color,
        bold=bold,
        underline="single" if under else None,
    )


@lru_cache(None)
def fill(color):
    return PatternFill("solid", fgColor=color)


@lru_cache(None)
def align(where="left", wrap=False, indent=0):
    return Alignment(horizontal=where, vertical="center", wrap_text=wrap, indent=indent)


def jump(cell, target):
    cell.hyperlink = Hyperlink(
        ref=cell.coordinate, location=f"'{target}'!A1", tooltip="打开" + target, display=cell.value
    )


def textcell(cell, val):
    if len(str(val)) > 32767:
        raise ValueError(f"Cell too long at {cell.parent.title} {cell.coordinate}")
    cell.value = str(val)
    cell.data_type = "s"


def block(
    ws,
    ri,
    left,
    right,
    label,
    bg,
    fg=INK,
    pt=10,
    bold=False,
    center=False,
    destination=None,
    wrap=False,
):
    if right > left:
        ws.merge_cells(start_row=ri, end_row=ri, start_column=left, end_column=right)
    cell = ws.cell(ri, left)
    textcell(cell, label)
    cell.fill = fill(bg)
    cell.font = font(fg, bold, pt, bool(destination))
    cell.alignment = align("center" if center else "left", wrap, 0 if center else 1)
    if destination:
        jump(cell, destination)
    return cell


def setup(ws, accent):
    ws.sheet_properties.pageSetUpPr.fitToPage = True
    ws.sheet_properties.tabColor = accent
    ws.sheet_view.showGridLines = False
    ws.sheet_view.zoomScale = 85
    ws.page_setup.orientation = "landscape"
    ws.page_setup.paperSize = ws.PAPERSIZE_A3
    ws.page_setup.fitToHeight = 0
    ws.page_setup.fitToWidth = 1
    ws.page_margins.left = 0.28
    ws.page_margins.right = 0.28
    ws.oddFooter.left.text = "HiMOHub     /     " + ws.title
    ws.oddFooter.right.text = "&P  /  &N"
    ws.sheet_format.defaultRowHeight = 21


def convert(key, val):
    # Preserve codes, accession numbers and text, including strings beginning with '='.
    if val == "":
        return None
    if key in IDENTIFIERS or not NUMBER.fullmatch(val):
        return val
    if re.fullmatch(r"-?\d+", val):
        return int(val) if len(val) < 16 else val
    x = float(val)
    if not math.isfinite(x) or (x == 0.0 and re.search(r"[1-9]", val.split("e")[0].split("E")[0])):
        return val
    return x


def fmt(key, x):
    if isinstance(x, int):
        return "#,##0"
    if x and (abs(x) < 0.001 or abs(x) >= 100000):
        return "0.00E+00"
    if key in ("fraction", "cell_share_1", "cell_share_0", "UMI_share_1", "UMI_share_0"):
        return "0.0%"
    return "0.0000" if abs(x) < 1 else "#,##0.000"


def qfield(key):
    return key in ("q", "p_bonf") or key.endswith("_q")


def read_table(folder, stem):
    path = ROOT / folder / (stem + ".tsv")
    with path.open(encoding="utf-8-sig", newline="") as fp:
        it = csv.reader(fp, delimiter="\t")
        hdr = next(it)
        if len(hdr) != len(set(hdr)):
            raise ValueError(f"Duplicate headers in {path}")
        rows = []
        for r in it:
            if not r:
                continue
            if len(r) != len(hdr):
                raise ValueError(f"Invalid column count in {path}, line {it.line_num}")
            rows.append(dict(zip(hdr, r)))
    return hdr, rows


def render(ws, spec, header, items):
    folder, stem, about = spec
    section, accent = sections[folder] if folder in sections else ("说明", NAVY)
    setup(ws, accent)
    n = len(header)
    rows = [[convert(key, r[key]) for key in header] for r in items]
    widths = []
    for j, key in enumerate(header):
        spans = [size(r[j]) for r in rows if isinstance(r[j], str)]
        cap = (
            50
            if key
            in (
                "top30",
                "panel",
                "caveat",
                "evidence",
                "support",
                "source_title",
                "project",
                "file_id",
                "test",
                "scale",
            )
            else 38
        )
        width = max(19 if j == 0 else 13, size(key) + 6, min(cap, max(spans, default=0) + 4))
        if ws.title == "研究速览":
            width = (24, 46, 35, 52)[j]
        if ws.title == "读表说明":
            width = (18, 44, 95)[j]
        if ws.title == "对照来源" and key == "project":
            width = 37
        widths.append(width)
    # Restrict introductory rows to the visible width on laptops.
    if sum(widths) < 135:
        widths[-1] += 135 - sum(widths)
    end = next((i for i in range(3, n + 1) if sum(widths[:i]) >= 135), n)
    for j, w in enumerate(widths, 1):
        ws.column_dimensions[col(j)].width = w
    ws.freeze_panes = "B4"
    ws.print_title_rows = "1:3"
    ws.row_dimensions[1].height = 32
    ws.row_dimensions[2].height = 46
    ws.row_dimensions[3].height = 28
    block(ws, 1, 1, 1, "返回目录", NAVY, WHITE, 10, True, True, "目录")
    title = (
        f"{section}    /    {ws.title}"
        if stem is None
        else f"{section}    /    {ws.title}           {folder}/{stem}.tsv"
    )
    block(ws, 1, 2, end, title, NAVY, WHITE, 12, True)
    block(ws, 2, 1, 1, f"{len(items):,} 条", shade(accent, 0.80), NAVY, 10, True, True)
    block(ws, 2, 2, end, about, shade(accent, 0.92), INK, 10, wrap=True)
    for j, key in enumerate(header, 1):
        c = block(
            ws,
            3,
            j,
            j,
            key,
            TEAL if qfield(key) else BLUE if folder == "atlas" else NAVY,
            WHITE,
            10,
            True,
        )
        if (
            key in HINTS
            and folder != "guide"
            and not (key in ("n1", "n0") and stem == "sensitivity")
        ):
            c.comment = Comment(HINTS[key], "HiMOHub")
            c.comment.width = 290
            c.comment.height = 72
    for ri, row in enumerate(rows, 4):
        rh = 22
        for j, (key, x) in enumerate(zip(header, row), 1):
            c = ws.cell(ri, j)
            color = INK
            bold = False
            bg = WHITE if ri % 2 == 0 else "F3F7FA"
            if j == 1:
                bg = shade(accent, 0.92 if ri % 2 == 0 else 0.87)
                bold = True
                color = NAVY
            if isinstance(x, str):
                textcell(c, x)
                nch = size(x)
                w = max(10, widths[j - 1] - 3)
                wrap = nch > w or "\n" in x
                c.alignment = align("left", wrap, 1 if j == 1 else 0)
                if wrap:
                    lines = max(2, math.ceil(1.08 * nch / w))
                    rh = max(rh, min(230, 16 * lines + 8))
                if key == "flag" and x:
                    bg = "FDE9DA"
                if key == "数据表":
                    jump(c, x)
                    color = BLUE
            elif x is not None:
                c.value = x
                c.number_format = fmt(key, x)
                c.alignment = align("right", False, 1)
                if qfield(key) and x < 0.05:
                    bg = MINT
                    color = TEAL
                    bold = True
            c.font = font(color, bold, 10, key == "数据表")
            c.fill = fill(bg)
        ws.row_dimensions[ri].height = rh
    ws.auto_filter.ref = f"A3:{col(n)}{len(items) + 3}"
    ws.print_area = f"A1:{col(n)}{len(items) + 3}"


def nav(ws, info, tables):
    setup(ws, NAVY)
    for x, w in zip("ABCDEFGH", (9, 23, 11, 19, 16, 23, 26, 22)):
        ws.column_dimensions[x].width = w
    ws.freeze_panes = "A8"
    ws.print_title_rows = "1:7"
    for i, h in enumerate((39, 32, 24, 32, 34, 10, 26), 1):
        ws.row_dimensions[i].height = h
    block(
        ws,
        1,
        1,
        8,
        "HiMOHub    /    人类炎症多组学图谱      ·      第六阶段研究数据表",
        NAVY,
        WHITE,
        16,
        True,
    )
    block(
        ws,
        2,
        1,
        8,
        "点击蓝色表名进入数据表。每张表左上角可返回目录。绿色数值表示该项多重校正结果小于 0.05，空白表示未报告或不适用。",
        PALE,
        MUTED,
        10,
        wrap=True,
    )
    main = [r for r in tables["对照来源"] if r["main"] == "1"]
    n1 = sum(int(r["union_n1"]) for r in main)
    n0 = sum(int(r["union_n0"]) for r in main)
    cards = [
        ("主分析比较", f"{len(main)} 项   /   {len(tables['单细胞主模型'])} 个谱系模型", BLUE),
        ("主分析供者合计", f"{n1} 病例   /   {n0} 参照", "276D9F"),
        ("单细胞 NMF 程序", f"{len(tables['NMF程序'])} 个", "726BAE"),
        ("Bulk 比较", f"{len(tables['Bulk对照'])} 项", "60A897"),
    ]
    for i, (label, value, accent) in enumerate(cards):
        block(ws, 3, 2 * i + 1, 2 * i + 1 + 1, label, shade(accent, 0.86), NAVY, 10, True, True)
        block(ws, 4, 2 * i + 1, 2 * i + 1 + 1, value, shade(accent, 0.94), NAVY, 12, True, True)
    block(
        ws,
        5,
        1,
        8,
        "主分析在每个研究内按供者去重。参照包含不同来源，不能全部当作健康人。皮肤与回肠的专题分析采用各自的纳入条件。",
        WHITE,
        MUTED,
        10,
        wrap=True,
    )
    for a, b, name in [
        (1, 1, "模块"),
        (2, 2, "工作表"),
        (3, 3, "行数"),
        (4, 6, "读表要点"),
        (7, 8, "来源文件"),
    ]:
        block(ws, 7, a, b, name, NAVY, WHITE, 10, True, a <= 3)
    for i, (title, (folder, stem, about)) in enumerate(info.items(), 8):
        ws.row_dimensions[i].height = max(39, 15 * math.ceil(size(about) / 48) + 6)
        bg = WHITE if i % 2 == 0 else PALE
        section, accent = sections.get(folder, ("说明", NAVY))
        block(ws, i, 1, 1, section, shade(accent, 0.78), NAVY, 10, True, True)
        block(ws, i, 2, 2, title, bg, BLUE, 10, True, False, title)
        block(ws, i, 3, 3, f"{len(tables[title]):,}", bg, MUTED, 10, False, True)
        block(ws, i, 4, 6, about, bg, INK, 10, wrap=True)
        block(
            ws,
            i,
            7,
            8,
            folder + "/" + stem + ".tsv" if stem else "scripts/workbook.py",
            bg,
            MUTED,
            9,
            wrap=True,
        )
    ws.print_area = "A1:H" + str(len(info) + 7)


def highlights(data):
    """Describe preselected examples without manual transcription. Each row links to its source sheet."""

    def tests(sheet, keys=("q",)):
        rows = [r for r in data[sheet] if all(r.get(k) for k in keys)]
        return (
            str(sum(all(float(r[k]) < 0.05 for k in keys) for r in rows)) + " / " + str(len(rows))
        )

    def select(sheet, **matches):
        (row,) = [r for r in data[sheet] if all(r[k] == v for k, v in matches.items())]
        return row

    def coef(r, field):
        return f"{float(r[field]):+.2f}  (q = {float(r['q']):.3g})"

    items = []

    def add(tab, question, value, scope):
        items.append(
            dict(zip(("数据表", "研究问题", "结果", "解释边界"), (tab, question, value, scope)))
        )

    add(
        "跨组织复现",
        "单个程序的病例效应能否跨器官同向复现？",
        tests("跨组织复现") + " 个程序通过校正",
        "考虑器官分组和多重检验。没有通过阈值的程序仍可能存在组织特异性效应。",
    )
    add(
        "程序配对复现",
        "T 细胞与髓系程序的相关性有多少跨器官复现？",
        tests("程序配对复现") + " 对通过主检验",
        "检验校正分组后的相关性。是否发生疾病特异改变需看 delta_q。",
    )
    add(
        "程序配对复现",
        "去除共有基因、调整深度和细胞比例，并检验置换结果后如何？",
        tests("程序配对复现", ("q", "adj_q", "perm_q", "exclusive_q")) + " 对同时通过四项检验",
        "该交集用于稳健性筛查。调整与置换属于分开的检验。",
    )
    add(
        "程序配对复现",
        "病例与参照的相关强度有差异吗？",
        tests("程序配对复现", ("delta_q",)) + " 对通过校正",
        "只计可估计 delta_q 的程序对。缺少统计证据不能证明两组等效。",
    )
    leftout = [
        r
        for r in data["逐一排除器官"]
        if r["pair"] == "BM_T_04__BM_MonoMac_01" and r["omit"] != "none"
    ]
    if leftout:
        add(
            "逐一排除器官",
            "BM_T_04 与 BM_MonoMac_01 逐一排除器官后，有多少次仍获支持？",
            f"{sum(float(r['q']) < 0.05 for r in leftout)} / {len(leftout)} 次通过校正",
            "剔除共有基因后检验。各次使用重叠供者，属于稳健性检查。",
        )
    add(
        "两队列同向性",
        "两个回肠组织队列是否显示一致的程序变化？",
        tests("两队列同向性") + " 项通过校正",
        "每个程序对应多个比较。组织芯片可支持整体方向，不能确定细胞来源。",
    )
    for tag, part in [("dL", "病灶"), ("dN", "非病灶")]:
        z = select("治疗与安慰剂", program="SK1", contrast=tag)
        add(
            "治疗与安慰剂",
            "第 84 天 SK1 " + part + "评分相对基线的变化与安慰剂相差多少？",
            coef(z, "effect"),
            "仅限 GSE201827 的该项组间比较，单位为评分差。",
        )
    for source in ["201827", "268958"]:
        r = select("参照切换", source=source, program="SK1", contrast="Lt<=N0_and_Lt>HCmedian")
        add(
            "参照切换",
            "GSE" + source + " 有多少人的 SK1 评分回落至自身基线非病灶水平，却仍高于健康中位数？",
            f"{r['hit']} / {r['denom']} 人 ({float(r['fraction']):.1%})",
            "这是程序评分按两种参照分类的差异，不能用作临床缓解判定。",
        )
    for cohort in ["A", "B"]:
        for group in ["normal", "uninflamed"]:
            r = select("上皮ROBO2", dataset=cohort, group1="inflamed", group0=group, subtype="all")
            add(
                "上皮ROBO2",
                cohort
                + " 组炎症回肠与"
                + ("正常参照" if group == "normal" else "同病无炎症组织")
                + "相比，ROBO2 上皮表达如何？",
                coef(r, "effect"),
                "效应为 log₂(1 + CPM) 之差。A 和 B 是同一计划的不重合供者子集。",
            )
    return items


def build():
    wb = Workbook()
    wb.properties.title = "HiMOHub 第六阶段研究数据表"
    wb.properties.creator = "HiMOHub"
    wb.active.title = "目录"
    guidance = ["模块", "字段或缩写", "解释"]
    tables = {"读表说明": [dict(zip(guidance, row)) for row in guide]}
    fields = {"读表说明": guidance}
    info = {
        "读表说明": (
            "guide",
            None,
            "本表解释常见缩写与数据口径。各数据表保留 TSV 原始列名，便于核对脚本与统计输出。",
        )
    }
    for folder, sheets in specs.items():
        for title, stem, about in sheets:
            if title in tables:
                raise ValueError(title)
            fields[title], tables[title] = read_table(folder, stem)
            info[title] = (folder, stem, about)
    info = {
        "研究速览": (
            "guide",
            None,
            "点击第一列可查原表。计数按各表校正值小于 0.05 汇总，分母只含可检验项。举例用于读表，完整结果请看各专题。",
        ),
        **info,
    }
    tables["研究速览"] = highlights(tables)
    fields["研究速览"] = list(tables["研究速览"][0])
    for title, spec in info.items():
        render(wb.create_sheet(title), spec, fields[title], tables[title])
    nav(wb.active, info, tables)
    # Verify the zipped package and internal destinations before replacing the published file.
    stream = BytesIO()
    wb.save(stream)
    stream.seek(0)
    check = load_workbook(stream)
    assert check.sheetnames == ["目录", *info]
    for i, name in enumerate(info, 8):
        sh = check[name]
        assert sh.max_row == 3 + len(tables[name]) and sh.max_column == len(fields[name])
        assert [c.value for c in sh[3]] == fields[name]
        assert sh["A1"].hyperlink.location == "'目录'!A1"
        assert check["目录"][f"B{i}"].hyperlink.location == f"'{name}'!A1"
        assert all(c.data_type != "f" for r in sh.iter_rows() for c in r)
    for ri, row in enumerate(tables["研究速览"], 4):
        assert check["研究速览"][f"A{ri}"].hyperlink.location == f"'{row['数据表']}'!A1"
    OUTPUT.parent.mkdir(exist_ok=True)
    OUTPUT.write_bytes(stream.getvalue())
    print(
        f"Workbook OK - {len(wb.sheetnames)} sheets, {sum(len(z) for z in tables.values())} rows including glossary, {OUTPUT.stat().st_size:,} bytes"
    )


if __name__ == "__main__":
    build()
