"""Create a filterable research inventory. Do not export participant-level metadata to this report."""

from pathlib import Path
import json, sqlite3, datetime, re, math, os
from openpyxl import Workbook, load_workbook
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.worksheet.hyperlink import Hyperlink
from openpyxl.utils import get_column_letter
from openpyxl.cell.cell import ILLEGAL_CHARACTERS_RE
from openpyxl.worksheet.dimensions import ColumnDimension
from functools import lru_cache
from unicodedata import east_asian_width

R = Path(__file__).resolve().parents[1]
out = R / "report"
out.mkdir(exist_ok=True)
audit = json.loads((R / "logs" / "audit.json").read_text())
db = sqlite3.connect((R / "source_registry.sqlite").as_uri() + "?mode=ro&immutable=1", uri=True)


def sql(text):
    return db.execute(text).fetchall()


def n(text):
    return sql("SELECT " + text)[0][0]


stamp = (
    datetime.datetime.fromisoformat(audit["built_utc"])
    .astimezone(datetime.timezone(datetime.timedelta(hours=8)))
    .strftime("%Y-%m-%d")
)
wb = Workbook()
wb.remove(wb.active)
blue = "276D9F"
green = "358374"
purple = "726BAE"
orange = "BF4C38"
navy = "153750"
cyan = "E9F3FA"
pale = "F2F8F7"


@lru_cache(None)
def fmt(color="FFFFFF", bold=False, size=10):
    return Font(name="Microsoft YaHei", size=size, color=color, bold=bold)


@lru_cache(None)
def fill(col):
    return PatternFill("solid", fgColor=col)


text = Alignment(horizontal="left", vertical="center", wrap_text=True)
num = Alignment(horizontal="right", vertical="center")


def width(x):
    return sum(2 if east_asian_width(c) in "FW" else 1 for c in x)


counts = {}


def sheet(title, desc, fields, widths, data, col=blue, freeze=1, formats=None):
    s = wb.create_sheet(title)
    s.sheet_view.showGridLines = False
    s.sheet_properties.pageSetUpPr.fitToPage = True
    s.sheet_properties.tabColor = col
    s.sheet_view.zoomScale = 85
    s.print_title_rows = "1:3"
    s.page_setup.orientation = "landscape"
    s.page_setup.fitToWidth = 1
    s.page_setup.fitToHeight = 0
    headers = fields.split("|")
    assert len(headers) == len(widths)
    for i, w in enumerate(widths, 1):
        s.column_dimensions[get_column_letter(i)].width = w
    stop = 0
    for i, w in enumerate(widths, 1):
        stop += w
        if stop >= 119:
            break
    for pos, msg, color, fc, ht, size in [
        (1, "HiMOHub     /     " + title + "      ·      " + stamp, navy, "FFFFFF", 32, 14),
        (2, desc, cyan, navy, 44, 10),
    ]:
        s.merge_cells(start_row=pos, start_column=1, end_row=pos, end_column=i)
        a = s.cell(pos, 1, msg)
        a.font = fmt(fc, pos == 1, size)
        a.alignment = text
        a.fill = fill(color)
        s.row_dimensions[pos].height = ht
    for i, h in enumerate(headers, 1):
        c = s.cell(3, i, h)
        c.font = fmt("FFFFFF", True)
        c.fill = fill(col)
        c.alignment = text
    s.row_dimensions[3].height = 33
    for j, row in enumerate(data, 4):
        assert len(row) == len(headers), (title, row)
        lines = 1
        for k, v in enumerate(row, 1):
            if v is None:
                continue
            a = s.cell(j, k)
            isnum = isinstance(v, (int, float))
            a.alignment = num if isnum else text
            if isnum:
                a.value = v
                a.number_format = (formats or {}).get(k, "#,##0" if type(v) == int else "#,##0.00")
            else:
                v = ILLEGAL_CHARACTERS_RE.sub("", str(v))[:32000]
                a.value = v
                a.data_type = "s"
                lines = max(lines, math.ceil(width(v) / (widths[k - 1] * 0.9)))
            a.font = fmt((col if k == 1 else navy), k == 1 and title == "开始使用")
            if j % 2 == 0:
                a.fill = fill("F2F7FB" if col in (blue, purple) else pale)
        s.row_dimensions[j].height = min(110, max(23, lines * 16 + 6))
    counts[title] = s.max_row - 3
    s.auto_filter.ref = f"A3:{get_column_letter(len(headers))}{max(3, s.max_row)}"
    s.freeze_panes = get_column_letter(freeze + 1) + "4"


stages = {
    "design_review": "复核研究设计",
    "metadata_review": "补齐样本注释",
    "scope_review": "核对人群与材料",
    "overlap_review": "排查来源复用",
    "paired_pilot": "配对试点",
    "no_screened_result": "暂缺初筛结果",
    "assay_collection": "按供者归并实验",
    "genetic_summary": "遗传汇总",
}
decisions = {
    "screened": "结果初筛",
    "annotation": "配套注释",
    "review_mtx": "核对矩阵配套",
    "subset_review": "按亚组复核",
    "review_species": "核对物种",
    "hold_structure": "结构问题",
    "exclude_mouse": "小鼠参考",
    "reuse_only": "全为二次数据",
    "defer": "等待下载",
    "hold_format": "核对格式",
}
nfile = n("count(*) from manifest")
done = n("count(*) from probes where state in ('ok','review')")
partial = nfile - done
total = n("sum(actual_bytes) from probes where state in ('ok','review')") / 1e12
proj = n("count(*) from studies")
dx = n("count(*) from v_disease_summary where project_labels>0")
mp = n("count(*) from v_modality_summary")
npaired = n("count(*) from v_pilot_qc")
block = n("count(*) from split_guard where n_project_ids>1")
lead = n("count(*) from geo_contrast_leads where both_at_least_3_gsm=1")
nmeta = n("count(*) from project_qc where study_class='patient_associated' and observation_rows>0")
review = n("count(*) from file_index where disposition not in ('screened','annotation','defer')")
mtx = n("count(*) from mtx_qc where check_result='dimensions_match'")
orald = n("count(*) from v_periodontitis")
intro = [
    (
        "先看这里",
        "文件盘点",
        f"{done:,} / {nfile:,}",
        f"已落盘约 {total:.3f} TB。另有 {partial} 份文件暂不纳入。",
        "暂缓与隔离",
        "只读取正式文件。下载队列独立运行。",
    ),
    (
        "覆盖范围",
        "系统与病种",
        f"{dx} / 60",
        "覆盖 9 个系统。空白病种保留一行，待补数据。",
        "病种覆盖",
        "一个项目可涉及多个病种。",
    ),
    (
        "覆盖范围",
        "来源项目",
        f"{proj:,}",
        f"病例研究相关项目中有 {nmeta:,} 个可关联到结构化观测。",
        "项目索引",
        "各库项目号有交叉，不能作为独立队列数。",
    ),
    (
        "覆盖范围",
        "检测标签",
        str(mp),
        "包含转录组、空间、蛋白、遗传及其他检测。",
        "组学覆盖",
        "多标签项目重复出现，按编号去重。",
    ),
    (
        "优先工作",
        "纵向配对",
        f"{npaired:,} 列",
        "按同一受试者的组织和访视对齐表达列。",
        "纵向配对",
        "按队列分别做表达质控和治疗分层。",
    ),
    (
        "优先工作",
        "数值检查",
        "4 张矩阵",
        "核对非有限值、完全相同列、恒定列和小数。",
        "配对矩阵质控",
        "银屑病两表含小数，先核实单位。",
    ),
    (
        "优先工作",
        "牙周炎",
        f"{orald} 个项目",
        "局部健康位点与独立健康人分开处理。",
        "牙周炎项目",
        "GSE10334 与 GSE16134 暂放同组，避免交叉验证。",
    ),
    (
        "优先工作",
        "跨组学对齐",
        "36 对标本",
        "牙龈 RNA 和甲基化按 AC 编码配对。",
        "牙龈多组学",
        "甲基化含负数，先确认原作者变换。",
    ),
    (
        "待审核",
        "病例对照",
        f"{lead} 组线索",
        "同项目、同组织、单一病种，病例和健康标签各至少 3 个 GSM。",
        "病例对照线索",
        "尚未确认独立人数、批次及对照适用性。",
    ),
    (
        "待审核",
        "复用风险",
        f"{block} 个项目",
        "共享记录或来源的项目放入同一复核组。",
        "来源重叠",
        "该分组仅用于避免误拆，不据此合并患者。",
    ),
    (
        "文件检查",
        "格式处理",
        "保留原件",
        "重新封装、转码的文件以相对路径记录。",
        "格式处理",
        "从 v_assets.review_path 读取候选路径。",
    ),
    (
        "文件检查",
        "复核与隔离",
        f"{review} 份",
        "按文件隔离空矩阵、物种疑点和复用风险等。",
        "暂缓与隔离",
        "同时核查样本及项目，不直接删除整个项目。",
    ),
    (
        "文件检查",
        "稀疏矩阵",
        f"{mtx:,} 组三件套",
        "核对矩阵行列数与特征、条形码列表长度。",
        "矩阵核查",
        "未逐个检查非零元素。",
    ),
    (
        "数据使用",
        "统计口径",
        "禁止混加",
        "GSM、检测、标本、细胞组合各有独立分母。",
        "字段说明",
        "空值表示未知或不适用。详见 README.md。",
    ),
]
sheet(
    "开始使用",
    "第一阶段登记和质控报告。筛选工作表查找研究。全量文件关系、样本索引及来源路径见同目录上一级的 SQLite 数据库。",
    "模块|指标|本次结果|解释|对应工作表|使用建议",
    [16, 19, 23, 50, 21, 49],
    intro,
    green,
)
s = wb["开始使用"]
for i, a in enumerate(intro, 4):
    c = s.cell(i, 5)
    c.hyperlink = Hyperlink(ref=c.coordinate, location="'" + a[4] + "'!A1", display=a[4])
    c.font = Font(name="Microsoft YaHei", size=10, color=blue, underline="single")
sheet(
    "病种覆盖",
    "按来源与项目号组合去重。登记数含未下载完的项目。病例相关项目需要进一步核对真实人群。",
    "病种编号|系统|疾病|项目总数|病例相关|遗传汇总|有观测记录|复用待查|有待下载",
    [14, 24, 38, 15, 16, 16, 16, 16, 16],
    sql("select * from v_disease_summary order by disease_id"),
)
sheet(
    "组学覆盖",
    "同一项目可关联多种技术。初筛仅表示至少有一个关联结果文件可供查阅，检测类型需逐文件确认。",
    "检测标签|项目数量|病种数量|有初筛结果的项目|有未下载文件的项目",
    [51, 17, 17, 24, 26],
    sql("select * from v_modality_summary order by projects desc,modality"),
)
sheet(
    "纵向配对",
    "每行一个项目和治疗臂。应答栏留空时使用原连续终点或原研究分类。患者数只在项目内统计。",
    "项目|药物或分组|配对人数|表达列|应答|中等应答|无应答|终点|组织与访视",
    [31, 22, 15, 14, 12, 14, 12, 18, 43],
    [
        (
            *r,
            {
                "GEO/GSE92415": "溃疡性结肠炎 · 结肠黏膜第 0、6 周",
                "GEO/GSE198520": "类风湿关节炎 · 滑膜治疗前后",
                "ArrayExpress/E-MTAB-14509": "银屑病 · 皮损与全血第 0、1、12 周",
            }[r[0]],
        )
        for r in sql("select * from paired_counts order by project,treatment")
    ],
    green,
)
sheet(
    "配对矩阵质控",
    "非整数值按距最近整数大于 10⁻⁷ 判断。芯片强度含小数符合预期。表中计数限入选列。相同列指文件内数值向量完全一致。",
    "项目|组织|表达列|特征行|重复特征ID数|非有限值|负值|非整数值|含小数的计数列|恒定列|相同列|文件",
    [31, 20, 13, 14, 19, 14, 12, 16, 20, 12, 12, 48],
    sql(
        "select project,tissue,n_columns,n_features,n_duplicate_ids,n_nonfinite,n_negative,n_noninteger,n_fractional_count_columns,n_constant_columns,n_identical_columns,name from pilot_matrix_qc order by project,tissue"
    ),
    green,
)


def projects(view):
    for r in sql(
        "select q.project,disease_ids,modalities,review_stage,screened_results,deferred,observation_rows,gsm,donor_codes,shared_gsm,block_projects,block_id,review_flags,title,study_url from "
        + view
        + " q order by q.project"
    ):
        yield (*r[:3], stages[r[3]], *r[4:])


fields = "研究项目|病种编号|检测标签|下一步|结果初筛文件|待下载|观测记录|GSM|GEO供者编码|共享GSM|同组项目|复核组编号|复核标记|标题或说明|来源网页"
widths = [40, 19, 36, 23, 18, 14, 15, 12, 17, 14, 14, 38, 52, 76, 69]
sheet(
    "牙周炎项目",
    "含牙周炎标签的全部来源。项目中可能含其他疾病、治疗、动物参照和复用标本。结合牙周炎 GEO 表判断。",
    fields,
    widths,
    projects("v_periodontitis"),
    green,
)
sheet(
    "牙周炎GEO",
    "同一人的参考位点不能作为独立健康对照。编码来自作者描述或标题，空白不推定人数。",
    "项目|GSM|牙周炎文字匹配|健康标签|其他对照|病变位点|参考位点|供者编码|两类位点均有|标题候选编码|复核建议",
    [23, 12, 21, 15, 15, 15, 15, 15, 19, 19, 61],
    sql("select * from geo_periodontitis order by n_codes_both_sites desc,n_gsm desc"),
    green,
)
sheet(
    "牙龈多组学",
    "GSE173078 与 GSE173081 按标本代码和表型核对。标本数仅在同一组学内计一次。两个项目均归属 GSE173082。",
    "标本来源与分组|对应标本数|元数据相符|批次类别数|建议",
    [36, 16, 18, 18, 58],
    [
        (name, total, ok, batches, "疾病分组严格分开。按标本配对，两种技术不能当作独立复现。")
        for name, total, ok, batches in sql(
            "select phenotype,count(*),sum(status='metadata_match'),count(distinct batch) from oral_assay_links group by phenotype"
        )
    ]
    + [
        (
            "GSE296447 · CITE-seq",
            n("count(*) from oral_cite_links"),
            None,
            None,
            "4 对 ADT 与 GEX 条形码表内容及顺序相同。诊断分组和细胞数尚待核定。",
        )
    ],
    green,
)
sheet(
    "项目索引",
    "每行一个来源项目。观测记录包括检测和细胞分层。GEO 供者编码仅作初筛。下一步为优先工作，所有风险见复核标记。",
    fields,
    widths,
    projects("project_qc"),
)
triage = {
    "review_design_first": "优先核对设计",
    "check_project_first": "先查项目风险",
    "small_groups": "样本量偏小",
    "overlap_labels": "两组间有同一编码",
    "incomplete_donor_labels": "供者编码不全",
    "few_donor_labels": "供者编码偏少",
    "review_visits": "核实访视或重复",
}
sheet(
    "病例对照线索",
    "同一研究同组织内的两组按病种拆分，不同病种可能共用对照。优先条目要求两组各有至少 3 个可区分编码且无已知重复或给药时间标记。仍需人工核对。",
    "项目|病种编号|疾病|组织宽类|病例GSM|健康标签GSM|病例编码|健康组编码|缺编码的GSM|两组共有编码|组内重复记录|时间或用药提示|下一步|复核组|项目处理建议",
    [25, 15, 34, 28, 16, 18, 16, 16, 18, 18, 18, 19, 24, 38, 24],
    [
        (*r[:-3], triage[r[-3]], r[-2], stages[r[-1]])
        for r in sql(
            "select c.project,c.disease_id,disease,tissue,case_gsm,healthy_label_gsm,n_case_codes,n_healthy_codes,n_unmapped,n_shared_codes,n_repeats,n_time_or_drug,triage,c.block_id,q.review_stage from contrast_triage c join diseases using(disease_id) join project_qc q using(project) order by triage!='review_design_first',triage!='review_visits',triage,c.disease_id,c.project"
        )
    ],
    purple,
)
sheet(
    "来源重叠",
    "列出共享记录或来源相联的项目对。只共享论文或集合的线索请在 overlap_pairs 表查看。共用来源并不证明受试者相同。",
    "项目 A|项目 B|证据类型|关联依据|共同病种|共享GSM|共享结果|共享注释|证据示例",
    [40, 40, 19, 32, 23, 13, 14, 14, 53],
    sql(
        "select project_a,project_b,case level when 'shared_record' then '共享记录' else '来源关联' end,reasons,shared_disease_ids,gsm_shared,result_files_shared,annotation_files_shared,evidence_example from overlap_pairs where level in ('shared_record','linked_source') order by level,project_a,project_b"
    ),
    purple,
)
sheet(
    "暂缓与隔离",
    "未完成的文件排在最前。大小为检查时点的十进制 GB，下载仍可能变化。隔离指暂停进入候选读取路径，原始文件仍保留。",
    "处理|项目|文件名|预期GB|实有GB|原因|文件键",
    [21, 48, 53, 16, 15, 48, 68],
    [
        (decisions[r[0]], *r[1:])
        for r in sql(
            "select disposition,projects,name,expected_bytes*1e-9,actual_bytes*1e-9,flags,file_id from v_assets join (select file_id,projects from manifest) using(file_id) where disposition not in ('screened','annotation') order by disposition!='defer',disposition,projects,name"
        )
    ],
    orange,
    1,
    {4: "0.0000", 5: "0.0000"},
)
sheet(
    "格式处理",
    "重封装和转码均在 normalized 下生成新副本，并记录 SHA-256。已确认可读的压缩 Excel 继续使用原文件。",
    "项目|文件|原始提示|结论|处理动作|副本相对路径|副本 SHA-256",
    [25, 56, 25, 17, 35, 72, 68],
    sql(
        "select project,name,finding,case outcome when 'normalized' then '另存副本' when 'verified' then '原件可读' else '待核查' end,action,relative_path,sha256 from corrections order by project,name"
    ),
    orange,
)
sheet(
    "矩阵核查",
    "按项目与标准化文件名前缀定位关联特征和条形码表，核对矩阵头及配套表行数。特征参考提示取前 500 行。",
    "项目|文件名|判定|行|列|条形码行数|特征行数|物种提示|文件键",
    [33, 54, 29, 15, 16, 18, 16, 16, 69],
    sql(
        "select projects,name,check_result,x.matrix_rows,x.matrix_cols,barcode_rows,feature_rows,reference_hint,x.file_id from mtx_qc x join manifest using(file_id) order by check_result='dimensions_match',projects,name"
    ),
    purple,
)
sheet(
    "蛋白代谢与菌群",
    "基于文件头的初筛。需核查单位、特征 ID、观测类型、检测下限与实验分组后再决定是否适合样本级分析。",
    "项目|检测标签|文件名|候选用途|格式|预览宽度|已知检测列|判定依据",
    [38, 40, 53, 25, 19, 15, 17, 68],
    [
        (
            *r[:3],
            {
                "sample_matrix_candidate": "候选定量表",
                "support": "配套注释",
                "support_candidate": "疑似注释",
                "summary_candidate": "疑似汇总",
                "other_modality": "其他组学",
                "review": "人工复核",
            }.get(r[3], r[3]),
            *r[4:],
        )
        for r in sql(
            "select project,modality,name,tier,format,preview_width,assay_columns,evidence from assay_files order by project,name"
        )
    ],
    purple,
)
sheet(
    "字段说明",
    "数据库提供来源和分析前检查。公开展示前另核对数据使用条款、临床分组及患者去重。",
    "字段或表|统计单位|含义与边界|查询建议",
    [34, 23, 61, 53],
    [
        (
            "project",
            "来源和登录号",
            "同一个研究可能在不同平台重复登记。",
            "studies 和 project_qc 按项目连接。",
        ),
        (
            "disease_id",
            "病种",
            "病种键保留前导零。一个项目可能涉及多个病种。",
            "用 project_modalities 确定关联。",
        ),
        (
            "file_id",
            "文件对象",
            "按 URL 与请求范围确定。相同内容可有不同地址。",
            "content_matches 仅收录完整计算哈希的小文件中的重复项。",
        ),
        (
            "review_path",
            "文件路径",
            "有初筛结果和注释才提供。格式副本为相对路径。",
            "以包含 SQLite 文件的目录为基准解析相对路径。",
        ),
        (
            "subject_key",
            "研究内候选供者",
            "仅在同项目和相同记录来源内使用。配对试点单独核对。",
            "禁止跨项目直接合计或据此反查身份。",
        ),
        (
            "unit",
            "记录单位",
            "GSM、检测、运行、标本或细胞分层含义不同。",
            "按项目和单位查看 v_cohort_completeness。",
        ),
        (
            "block_id",
            "复用复核组",
            "强关联项目保守分组。单独成组也可能存在复用。",
            "暂不将同组项目分入发现集与验证集。",
        ),
        (
            "v_pilot_qc",
            "表达列",
            "样本、访视、组织和列序号与数值检查一一对应。",
            "data_col_1based 包含特征列，从 1 起算。",
        ),
        (
            "review_stage",
            "复核优先级",
            "项目级下一步。结构检查通过后仍需核查样本与分析设计。",
            "同时查看 review_flags 和文件表。",
        ),
        (
            "deferred",
            "项目内待下载数",
            "仅计算本次检查时未获取的对象。",
            "按 file_id 去重，大小以文件表为准。",
        ),
    ],
    green,
)
dest = out / "HiMOHub_第一阶段质控与队列索引.xlsx"
wb.save(dest)
test = load_workbook(dest, read_only=True)
for name, numrows in counts.items():
    assert test[name].max_row == numrows + 3
assert (
    counts["病种覆盖"] == 60
    and counts["项目索引"] == proj
    and counts["矩阵核查"] == n("count(*) from mtx_qc")
)
test.close()
print(dest, counts, flush=True)
