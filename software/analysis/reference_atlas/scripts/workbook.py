from records import *
from openpyxl import Workbook, load_workbook
from openpyxl.styles import Font, Alignment, PatternFill, Border, Side
from openpyxl.utils import get_column_letter as col
from openpyxl.worksheet.dimensions import ColumnDimension
from openpyxl.formatting.rule import DataBarRule
from openpyxl.worksheet.table import Table, TableStyleInfo
from openpyxl.worksheet.page import PageMargins
import re

wb = Workbook()
wb.remove(wb.active)
names = {
    "cell": "单细胞",
    "nucleus": "单核",
    "lineage": "大类编码",
    "label": "大类名称",
    "n": "记录数",
    "training": "全局参考数",
    "source_labels": "沿用来源注释",
    "support": "平均簇投票比例",
    "projects": "项目数",
    "blocks": "来源组数",
    "donor_codes": "供者编号数",
    "case": "病例组",
    "control": "对照组",
    "subtyped_clusters": "细分命名簇",
    "subtyped_profiles": "细分命名记录",
    "unpartitioned_profiles": "待细分记录",
    "cluster": "簇编号",
    "name": "英文名称",
    "markers": "标志基因",
    "confidence": "置信等级",
    "basis": "命名依据",
    "kind": "注释层级",
    "paired_donors": "可配对供者数",
    "projects_ge3_donors": "≥3 配对供者的项目数",
    "markers_majority_positive": "过半供者中升高的标志数",
    "top_tissue": "主要组织",
    "top_tissue_fraction": "主要组织占比",
    "top_project": "主要项目",
    "top_project_fraction": "主要项目占比",
    "lineage_review": "大类复核",
    "group": "分类",
    "profiles": "记录数",
    "linked": "有供者编号的记录",
    "project": "登记项目",
    "status": "纳入情况",
    "cases": "病例组记录",
    "controls": "对照组记录",
    "units": "矩阵分片数",
    "previous": "上版进度",
    "canonical": "采用的来源",
    "reason": "原因或来源说明",
    "block": "来源组",
    "registry_codes": "初筛疾病编码",
    "title": "项目名称",
    "url": "链接",
    "gene": "基因",
    "rank": "排序",
    "name_marker": "命名基因标记",
    "mean_in": "簇内均值",
    "mean_rest": "同类其他簇均值",
    "detected_in": "簇内检出率",
    "detected_rest": "同类其他簇检出率",
    "donor_positive": "升高供者",
    "donor_negative": "降低供者",
    "donor_median_delta": "供者中位差",
    "projects_positive_ge3": "≥3 人且中位差为正的项目数",
    "landmarks": "用于核查的记录",
    "known_donors": "有编号的供者",
    "paired_projects": "可配对项目数",
    "projects_positive_paired": "有配对且中位差为正的项目数",
}


def data(file):
    return pd.read_csv(file, sep="\t", keep_default_na=False)


def page(label, title, note, df, rename=True):
    ws = wb.create_sheet(label)
    ws.sheet_view.showGridLines = False
    k = len(df.columns)
    last = col(k)
    end = 4 + len(df)
    ws.freeze_panes = "C5" if k > 5 else "A5"
    for i, (v, bg, sz, h) in enumerate([(title, "112F4B", 16, 34), (note, "E6F2F5", 11, 43)], 1):
        ws.merge_cells(f"A{i}:{last}{i}")
        t = ws.cell(i, 1, v)
        t.fill = PatternFill("solid", fgColor=bg)
        t.font = Font(
            name="Microsoft YaHei", size=sz, bold=i == 1, color="FFFFFF" if i == 1 else "15405B"
        )
        t.alignment = Alignment(wrap_text=True, vertical="center", indent=1)
        ws.row_dimensions[i].height = h
    ws.row_dimensions[3].height = 6
    ws.row_dimensions[4].height = 32
    for j, key in enumerate(df.columns, 1):
        title = names.get(key, key) if rename else key
        cell = ws.cell(4, j, title)
        cell.font = Font(name="Microsoft YaHei", size=10, bold=True, color="FFFFFF")
        cell.fill = PatternFill("solid", fgColor="276D9F")
        cell.alignment = Alignment(vertical="center", wrap_text=True)
        width = max(len(title) * 2 + 4, 16)
        if key in ["basis", "reason", "title", "说明", "判读要点", "方法与边界"]:
            width = 66
        if key in [
            "project",
            "name",
            "canonical",
            "markers",
            "url",
            "top_project",
            "label",
            "top_tissue",
        ]:
            width = 45
        if key in [
            "status",
            "previous",
            "block",
            "kind",
            "group",
            "英文分组",
            "指标",
            "范围",
            "lineage",
            "gene",
        ]:
            width = 28
        if key in ["cluster", "confidence"]:
            width = 15
        ws.column_dimensions[col(j)].width = width
    for i, row in enumerate(df.itertuples(index=False, name=None), 5):
        ws.row_dimensions[i].height = (
            42 if label in ["项目清单", "亚群命名", "总览", "分组说明"] else 23
        )
        for j, (key, v) in enumerate(zip(df.columns, row), 1):
            if pd.isna(v):
                v = None
            c = ws.cell(i, j, v)
            if isinstance(v, str):
                c.data_type = "s"
            color = "193953"
            bg = "F0F6FA" if i % 2 else "FFFFFF"
            if key == "confidence":
                bg = {"high": "BAE0D5", "moderate": "FFE5B0", "low": "F7D5CD"}.get(v, bg)
            if key == "status" and v == "included":
                bg = "C9E7DE"
            c.fill = PatternFill("solid", fgColor=bg)
            c.alignment = Alignment(vertical="center", wrap_text=True)
            c.font = Font(name="Calibri", size=11, bold=j == 1, color=color)
            if key in [
                "top_tissue_fraction",
                "top_project_fraction",
                "detected_in",
                "detected_rest",
                "support",
            ]:
                c.number_format = "0.0%"
            elif isinstance(v, (int, float)):
                c.number_format = "#,##0" if float(v).is_integer() else "0.000"
    ws.auto_filter.ref = f"A4:{last}{end}"
    ws.print_title_rows = "1:4"
    ws.sheet_properties.pageSetUpPr.fitToPage = True
    ws.page_setup.fitToWidth = 1
    ws.page_setup.fitToHeight = 0
    ws.page_setup.orientation = "landscape"
    if "n" in df or "profiles" in df:
        t = col(list(df.columns).index("n" if "n" in df else "profiles") + 1)
        ws.conditional_formatting.add(
            f"{t}5:{t}{end}",
            DataBarRule(
                start_type="num", start_value=0, end_type="max", color="8AB6D6", showValue=True
            ),
        )


P = data("release/projects.tsv")
C = data("release/clusters.tsv")
G = data("release/clinical_groups.tsv")
L = data("release/lineages.tsv")
M = data("names/marker_support.tsv")
overview = [
    [
        "全量图谱",
        int(P.profiles.sum()),
        "记录",
        "同一张图谱中保留单细胞和单核。主图所有坐标均进入密度栅格。",
    ],
    ["单细胞", int(P.cell.sum()), "细胞", "各项目保留原始表达矩阵、筛选行号和供者信息。"],
    ["单核", int(P.nucleus.sum()), "细胞核", "同一供者可能同时有单细胞与单核数据。"],
    [
        "直接纳入",
        int((P.profiles > 0).sum()),
        "登记项目",
        "379 个 RNA 登记项目逐一核查。240 个来源组按既有标识归并。",
    ],
    [
        "供者编号",
        3643,
        "关联后编号",
        "19,085,940 条记录关联供者编号。跨项目缺少统一身份键，不能据此确定独立患者总数。",
    ],
    ["共同分析空间", 25870, "基因", "各数据源未覆盖的基因有单独掩码。均值为每万归一化后取 log1p。"],
    ["大类", len(L) - 1, "已注释大类", "另外保留 Unresolved。对 33 个已命名大类分别建图和聚类。"],
    [
        "非汇总簇",
        sum(C.kind != "unresolved_pool"),
        "簇",
        "细分簇与生物学类型并非一一对应。编号尾号 .00 为未细分池。",
    ],
    [
        "细分命名",
        sum(C.kind == "named_cluster"),
        "簇",
        "亚群名可重复。高、中置信组使用细分名称，低置信组以大类与标记或混合信号描述。",
    ],
    [
        "供者内核查",
        int((C.paired_donors.replace("", 0).astype(float) >= 3).sum()),
        "簇",
        "同一供者、同组织、同模式下与同一大类的其他细胞比较。该核查使用建图参考数据。",
    ],
]
page(
    "总览",
    "HiMOHub    人体炎症单细胞与单核联合图谱",
    "数据版本 reference atlas     |     统计单位为细胞或细胞核。所有工作表均可筛选。",
    pd.DataFrame(overview, columns=["指标", "数值", "单位", "判读要点"]),
    False,
)
page(
    "分组说明",
    "01    样本分组",
    "病例组、对照组用于主图比较。其他组仅进入全局图谱，供者编号与项目数跨行可重叠。",
    G,
)
page(
    "细胞大类",
    "02    大类与测序模式",
    "每行给出单细胞、单核及明确分组的记录数。未定类单列显示。",
    L,
)
page(
    "亚群命名",
    "03    谱系内重聚类",
    "可配对供者和标志支持来自参考细胞。成牙本质细胞、肝星状细胞使用各自的全量记录。",
    C[
        "cluster lineage name confidence n cell nucleus projects donor_codes paired_donors projects_ge3_donors markers top_tissue top_tissue_fraction top_project top_project_fraction lineage_review basis kind".split()
    ],
)
page(
    "标志基因",
    "04    标志基因及供者内方向",
    "检出率和均值使用建图参考细胞。供者差值为簇内均值减同一大类其他簇均值，零差值不计入升高或降低。",
    M[
        "cluster lineage gene rank name_marker landmarks paired_donors donor_positive donor_negative donor_median_delta projects_ge3_donors projects_positive_ge3 mean_in mean_rest detected_in detected_rest".split()
    ],
)
page(
    "项目清单",
    "05    379 个登记项目核查",
    "profiles 为实际贡献到联合图谱的非重复记录数。初筛疾病编码只表示检索范围，不能作为患者诊断。",
    P,
)
target = "report/HiMOHub_atlas_inventory.xlsx"
wb.save(target)
book = load_workbook(target, read_only=True)
print([(x.title, x.max_row) for x in book.worksheets])
assert book["项目清单"].max_row == 383
