from base import *
import openpyxl as x, re
from openpyxl.styles import PatternFill, Font, Alignment
from openpyxl.utils import get_column_letter as col
from openpyxl.formatting.rule import CellIsRule

w = x.Workbook()
w.remove(w.active)
blue = "276D9F"
teal = "60A897"
red = "E05F48"
dark = "193753"


def fill(s):
    return PatternFill("solid", fgColor=s)


def sheet(name, cap, items, shade=blue, first=None):
    data = list(items)
    head = first or list(data[0])
    n = len(head)
    a = w.create_sheet(name)
    a.sheet_view.showGridLines = False
    a.sheet_properties.pageSetUpPr.fitToPage = True
    a.sheet_properties.tabColor = shade
    a.merge_cells(start_row=1, start_column=1, end_row=1, end_column=max(3, min(n, 12)))
    c = a["A1"]
    c.value = "HiMOHub    /    " + cap
    c.font = Font(name="Microsoft YaHei", size=13, color="FFFFFF", bold=True)
    c.fill = fill(dark)
    c.alignment = Alignment(vertical="center", wrap_text=True)
    a.row_dimensions[1].height = 42
    fm = Font(name="Microsoft YaHei", size=10, bold=True, color="FFFFFF")
    for j, s in enumerate(head, 1):
        c = a.cell(2, j, s)
        c.font = fm
        c.fill = fill(shade)
        c.alignment = Alignment(vertical="center")
        sample = [str(r.get(s, "")) for r in data[:450]]
        size = lambda v: sum(2 if ord(ch) > 127 else 1 for ch in v)
        width = max([size(s) + 3, 14] + [size(t) + 2 for t in sample])
        a.column_dimensions[col(j)].width = min(width, 51 if name != "阅读说明" else 96)
    a.row_dimensions[2].height = 24
    for i, row in enumerate(data, 3):
        h = 1
        for j, s in enumerate(head, 1):
            v = row.get(s, "")
            if isinstance(v, str):
                v = re.sub("[\x00-\x08\x0b\x0c\x0e-\x1f]", "", v)
                if s not in (
                    "disease_id",
                    "disease_ids",
                    "registered_ids",
                    "diseases",
                    "project",
                    "disease",
                    "read",
                    "key",
                    "gene",
                    "基因",
                    "symbol",
                    "feature",
                    "alias",
                    "chromosome",
                    "number",
                    "status",
                    "说明",
                ) and re.fullmatch(r"-?(?:0|[1-9][0-9]*)(?:\.[0-9]+)?(?:[eE][+-]?[0-9]+)?", v):
                    v = int(v) if re.fullmatch("-?\\d+", v) else float(v)
            c = a.cell(i, j, v)
            if isinstance(v, str):
                c.data_type = "s"
                h = max(h, 1 + int(size(v) / max(12, a.column_dimensions[col(j)].width - 3)))
            if isinstance(v, float):
                c.number_format = "0.00E+00" if v and abs(v) < 0.001 else "0.0000"
            if isinstance(v, int) and v > 999:
                c.number_format = "#,##0"
            c.font = Font(name="Microsoft YaHei", size=10, color=dark, bold=(j == 1))
            c.alignment = Alignment(vertical="center", wrap_text=True)
            if i % 2 == 0:
                c.fill = fill("EEF5F9")
        a.row_dimensions[i].height = max(22, min(85, 16 * h))
    a.freeze_panes = "B3"
    a.auto_filter.ref = "A2:" + col(n) + str(len(data) + 2)
    a.sheet_view.zoomScale = 85
    if "q" in head:
        l = col(head.index("q") + 1)
        a.conditional_formatting.add(
            f"{l}3:{l}{len(data) + 2}",
            CellIsRule(operator="lessThan", formula=["0.05"], fill=fill("D8EEE7")),
        )


read = [
    (
        "分析范围",
        "本次补充包覆盖第 3、4 步及第 5 步首轮探索。旧版保留。新增与复核按角色分开。",
        "先读说明，再筛选明细",
    ),
    (
        "疾病覆盖",
        "原 51 个病种有比较。9 个补入病种均有可复算组间比较，含 1 个使用论文图表公开观测点的病种。",
        "新增九病种、疾病覆盖",
    ),
    (
        "项目与模型",
        "391 个补充比较来自 178 个项目，跨版本合计 686 个项目编号。不同技术和分组可能复用受试者。",
        "模型总表按 role 筛选",
    ),
    (
        "证据分层",
        "supplement 为新比较。expanded_panel 为原 42 个设计扩展。replacement 替代单核模型。recheck 为代谢组复算。technical 和 proxy 均不进入疾病证据主统计。",
        "角色汇总",
    ),
    (
        "未建模项目",
        "原 bulk 759 项中 96 项本次进入模型。仍有 663 项。由原始标签、平台映射、独立性、质量等原因决定。",
        "Bulk登记",
    ),
    (
        "基因型证据",
        "两个完整 ZIP 尚未下载完。795 份作者表均已通过校验。不同模型和汇总方法不能合并计数。",
        "遗传汇总、下载快照",
    ),
    (
        "跨病种解释",
        "104 个候选经逐病剔除后保留。若合并排除 CD 和 UC，则均未通过剩余病种的同类检验。",
        "候选基因、复现研究",
    ),
    (
        "配套文件",
        "完整检验保存在 SQLite、分组表和压缩 TSV。模型编码、源项目和分组可追溯。Q 值按各模块指定检验家族计算。",
        "目录 README.md",
    ),
    (
        "解读限制",
        "标本数、患者数和配对数的含义不同。非显著结果不排除临床效应。跨样本相关不能推断治疗效应或因果关系。",
        "各目录 README.md",
    ),
]
sheet(
    "阅读说明",
    "公开组学再分析   ·   2026 年 12 月 18 日",
    [dict(主题=k, 说明=t, 对应工作表=l) for k, t, l in read],
)
groups = [
    ("新增九病种", "此前缺少比较的疾病及代表模型", "report/coverage"),
    ("疾病覆盖", "60 个病种的补充情况", "report/diseases"),
    ("角色汇总", "按证据角色分层", "report/by_role"),
    ("组学统计", "项目数不可跨行累加", "report/by_assay"),
    ("模型总表", "478 个比较及复核任务的分组、样本及检验数", "report/models"),
    ("Bulk登记", "原有 759 个暂缓项目的复核和去向", "bulk/registry"),
    ("空间登记", "空间组学项目级处置", "spatial/registry"),
    ("甲基化登记", "原 147 个项目，不含外部补充的 GSE156669", "methyl/registry"),
    ("蛋白登记", "蛋白和流式资源", "protein/registry"),
    ("扩展组学", "ATAC、免疫组库和微生物组", "extended/summary"),
    ("代谢复核", "37 个原有比较的稳健性", "metabolite/summary"),
    ("下载快照", "快照时点见 observed_utc，单位为字节", "genetics/progress"),
    ("遗传汇总", "795 份已核对汇总表，独立信号不计作显著基因数", "genetics/source_index"),
    ("复现研究", "入选的 10 个 bulk 研究，模型编号对应上一版", "integration/design"),
    ("双研究复现", "5 个疾病的研究内共同基因与复现数", "integration/summary"),
    ("候选基因", "104 个候选和去除肠病的敏感性分析", "integration/candidates"),
    ("肾小球", "狼疮性肾炎，三项研究合取检验", "integration/kidney"),
    ("甲基化与RNA", "组织 RNA 和 TSS 甲基化的共同证据", "integration/rna_methyl_hits"),
    ("血清与RNA", "血清 Olink 和结肠 RNA 对照", "integration/serum"),
    ("补充对照", "治疗前后、病变部位与复用队列单列", "integration/heldout"),
]
for i, (a, b, p) in enumerate(groups):
    sheet(a, b, rows(p + ".tsv"), blue if i < 5 else teal if i < 13 else "726BAE")
dest = "report/HiMOHub_分析与证据索引.xlsx"
w.save(dest)
q = x.load_workbook(dest, read_only=True)
assert (
    q["Bulk登记"].max_row == 761 and q["模型总表"].max_row == 480 and q["新增九病种"].max_row == 11
)
assert q["新增九病种"]["A3"].value == "02.08"
print(len(q.sheetnames), "sheets checked")
