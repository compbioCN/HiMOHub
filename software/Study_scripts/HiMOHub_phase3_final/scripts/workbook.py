from base import *
from openpyxl import Workbook, load_workbook
from openpyxl.styles import PatternFill, Font, Alignment
from openpyxl.utils import get_column_letter
from openpyxl.cell.cell import ILLEGAL_CHARACTERS_RE
import re, math

c = db(ROOT / "HiMOHub_atlas.sqlite")
b = Workbook()
b.remove(b.active)
b.properties.creator = "HiMOHub"
b.properties.title = "人类炎症多组学图谱 · 第三阶段"
path = "report/HiMOHub_第三阶段总表.xlsx"


def sheets():
    yield (
        "阅读指南",
        "项目 统计值 说明".split(),
        [
            ("分析口径", "2026-12-18", "公开人体研究的现有数据。所有模型为探索性分析。"),
            (
                "登记范围",
                "9 个系统，60 个病种",
                "登记 3,142 个项目。登记病种与实际比较的病种分别列出。",
            ),
            (
                "进入主模型",
                "510 个项目，51 个病种",
                "1,170 个模型。14,760,173 条特征结果，包含未显著项。",
            ),
            (
                "单细胞和单核",
                "8,272,398",
                "扣除已查明的重复，含 4,516 个仅用于描述的细胞。标本可能跨研究复用。",
            ),
            (
                "模型覆盖",
                "323 个大类或混合模型",
                "196 个亚型模型重用原细胞。项目内按供者或可追溯样本聚合。",
            ),
            (
                "bulk 登记",
                "372 / 1,131",
                "524 项主流程比较。滑膜 GSE228953 另有一项疾病对照，计入主库。",
            ),
            (
                "优先候选",
                "107 个",
                "按前期单细胞、补充 bulk、同病种多层信号与共定位四项筛查。各项可能相关。",
            ),
            (
                "组别与方向",
                "n1、n0",
                "依次为目标、参照。配对看 unit。效应方向取决于具体比较，跨平台尺度不可直接合并。",
            ),
            (
                "细胞表达与占比",
                "25,109 条候选记录",
                "cell_readout 同时给出表达与占比及各自人数。未检出差异不能证明没有差异。",
            ),
            (
                "炎症程序",
                "8 组探索性基因集",
                "查看实际测得的基因。q 值在表内指定的检验范围内校正。复现不代表强度相同。",
            ),
            (
                "回肠复核",
                "同一资源两组",
                "两组均同向且联合 BH < 0.05。来源重叠，不能算外部独立验证。",
            ),
            (
                "甲基化",
                "牙龈同探针比较",
                "信号和 β 的尺度不同，仅比较方向。未充分控制细胞组成与所有芯片因素。",
            ),
            (
                "GWAS",
                "956 份，947 份可定位",
                "窗口为基因区间两侧各 25 kb。最小 P 为变异层面，不能定位因果基因。",
            ),
            (
                "全量结果",
                "HiMOHub_atlas.sqlite",
                "仅候选共定位、窗口阈值命中等收在工作簿。完整检验、来源、技术限制见数据库与 README。",
            ),
            ("附加分析", "repair 与 combat", "来源修复和诊断字段冲突的复核单列，未混入主表统计。"),
        ],
    )

    def records(t, q):
        z = c.execute(q)
        return t, [a[0] for a in z.description], z

    for name, q in [
        ("疾病覆盖", "select *from coverage order by disease_id"),
        (
            "候选索引",
            "select *from priority order by signals desc,n_shared desc,multi_dx desc,gene",
        ),
        ("跨系统程序", "select *from recurrent order by p"),
        ("跨系统bulk", "select *from transfer order by p"),
        ("疾病代表比较", "select *from transfer_source order by gene,disease_id"),
        ("安慰剂变化差", "select *from controlled order by q"),
        ("候选分病种", "select *from gene_disease order by gene,disease_id"),
        ("回肠两组复核", "select *from ibd_check order by p"),
        ("SORBS1敏感性", "select *from sensitivity"),
        ("甲基化设计", "select *from methyl_screen"),
        ("牙龈同探针", "select *from cpg_pair order by p"),
        ("单细胞分组", "select *from sc_summary"),
        ("大类表达检验", "select *from sc_tests"),
        ("大类比例", "select *from composition where scope='broad'"),
        ("亚型检验", "select *from fine_tests"),
        ("亚型比例", "select *from fine_composition"),
        ("细胞程序", "select *from program order by p"),
        ("细胞评分", "select *from state"),
        ("抗体标签", "select *from adt order by p"),
        ("候选表达及比例", "select *from cell_readout order by gene,disease_id,id"),
        ("bulk评分", "select *from bulk_scores"),
        ("bulk来源分组", "select *from source_block order by block_id,project"),
        ("滑膜与多组学", "select *from comparison where category='multi'"),
        ("空间邻域", "select *from spatial_niche"),
        ("蛋白和流式", "select *from protein_flow order by p"),
        ("候选共定位", "select *from coloc where candidate=1 order by h4 desc"),
        ("GWAS研究", "select *from traits"),
        ("GWAS窗口命中", "select *from gwas where p_min<5e-8 order by p_min"),
        ("主库模型", "select *from comparison order by id"),
        ("项目总账", "select *from projects order by project"),
        ("H5AD核对", "select *from h5ad"),
    ]:
        yield records(name, q)


size = {}
for j, (name, keys, vals) in enumerate(sheets()):
    w = b.create_sheet(name)
    w.append(keys)
    w.freeze_panes = "B2"
    w.sheet_view.showGridLines = True
    color = ["276D9F", "726BAE", "468778", "276D9F"][j % 4]
    w.sheet_properties.tabColor = color
    w.row_dimensions[1].height = 26
    for a in w[1]:
        a.fill = PatternFill("solid", fgColor=color)
        a.font = Font(name="Calibri", size=11, bold=True, color="FFFFFF")
        a.alignment = Alignment(vertical="center", horizontal="center")
    for i, k in enumerate(keys):
        width = max(14, len(k) + 6)
        if k in (
            "gene",
            "disease",
            "system",
            "label",
            "lineage",
            "tissue",
            "gene_name",
            "subtype",
            "modality",
            "cell_label",
            "contrast",
            "job",
            "project",
            "groups",
            "unit",
            "role",
            "cell_type",
            "protein_id",
            "model",
            "case_label",
            "criteria",
            "scale",
            "项目",
            "统计值",
        ):
            width = 28
        if k in (
            "filename",
            "title",
            "notes",
            "selection",
            "condition",
            "trait",
            "reason",
            "genes",
            "file_id",
            "stage3_disposition",
            "url",
            "contrasts",
        ):
            width = 52
        if not j:
            width = [25, 28, 102][i]
        w.column_dimensions[get_column_letter(i + 1)].width = width
    for z in vals:
        clean = []
        for x in z:
            if isinstance(x, str):
                x = ILLEGAL_CHARACTERS_RE.sub("", x)
                if x.startswith("="):
                    x = "'" + x
                assert len(x) < 32767
            if isinstance(x, float):
                assert math.isfinite(x)
            clean.append(x)
        w.append(clean)
        if j == 0:
            w.row_dimensions[w.max_row].height = 26
    w.auto_filter.ref = w.dimensions
    size[name] = w.max_row - 1
b.save(path)
f = load_workbook(path, read_only=True, data_only=True)
assert (
    {w.title: w.max_row - 1 for w in f} == size
    and size["候选表达及比例"] == 25109
    and size["项目总账"] == 3142
)
for w in f:
    assert next(w.values)[0] is not None
f.close()
Path("logs/workbook.json").write_text(json.dumps(size, ensure_ascii=False, indent=2))
print(len(size), sum(size.values()))
