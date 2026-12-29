import pandas as pd, shutil, json, re
from pathlib import Path
from collections import Counter

old = Path("../program_catalog")
idx = pd.read_table(old / "release/panel_index.tsv", keep_default_na=False)
details = pd.read_table(old / "release/findings.tsv").set_index("figure")
eng = dict(
    re.findall(r"^##\s+(\w+)\s+(.+)$", (old / "release/Figure_legends.md").read_text(), re.M)
)
panels = []
stats = []
results = []


def add(code, source, legend, test="Descriptive", detail=""):
    f = code[:-1]
    panels.append(dict(figure=f, panel=code, data=source, legend=legend))
    stats.append(dict(panel=code, data=source, test=test, detail=detail or legend))


def result(f, t, q, s, en):
    results.append(dict(figure=f, title=t, question=q, summary=s, english_title=en))


for orig, t in [("F2", "S18"), ("F9", "S19"), ("F10", "S20"), ("S1", "S21")]:
    o = old / "output" / orig
    d = Path("output", t)
    (d / "panels").mkdir(parents=True, exist_ok=True)
    info = json.loads((o / (orig + ".json")).read_text())
    (d / (t + ".json")).write_text(json.dumps(info, indent=2))
    for suf in [".pdf", ".png"]:
        shutil.copy2(o / (orig + suf), d / (t + suf))
    for r in idx[idx.figure == orig].itertuples():
        c = t + r.panel[-1]
        shutil.copy2(old / r.panel_pdf, d / "panels" / (c + ".pdf"))
        add(c, str(old / r.data), r.legend, r.test, r.detail)
        stats[-1]["data"] = str(old / r.stats_data)
    v = details.loc[orig]
    result(t, v.title, v.question, v.summary, eng.get(orig, "Cell-state comparisons"))
for f in Path("output/F2/panels").glob("*.pdf"):
    if f.stem[-1] not in "ABCD":
        arch = Path("review/program_catalog_originals")
        arch.mkdir(exist_ok=True)
        shutil.move(f, arch / f.name)
add(
    "F1A",
    "overview/specimens.tsv",
    "Counts from 260 single-cell and single-nucleus projects grouped into 240 source groups. Oral includes gingiva, oral mucosa and dental pulp. Joint includes synovial tissue, fluid, cartilage and enthesis. Lung includes airway tissue. Counts refer to named profiles.",
)
add("F1B", "portal/derived/clusters.tsv", idx[idx.panel == "F1B"].legend.iloc[0])
for r in pd.read_table("overview/cellmap_panels.tsv").itertuples():
    label = re.sub(
        r"Within-lineage UMAP of ([0-9,]+) (.+?) profiles",
        lambda m: "Within-lineage UMAP of "
        + m[1]
        + " profiles from "
        + {"t cells": "T cells", "b cells": "B cells"}.get(m[2], m[2]),
        r.legend,
    )
    add(r.panel, r.data, label)
add(
    "F1D",
    "overview/assays.tsv",
    "Eight groups of 25 assay labels across 3,151 registrations with 3,142 project identifiers. Counts represent registration records, including studies with metadata only. The atlas includes 236 cell-only, 22 nucleus-only and two mixed projects.",
)
add(
    "F1E",
    "overview/tissue_key.tsv",
    "All 94 reported sample labels map to 33 specimen groups. Each number gives the total profiles and each stacked bar shows the proportions of cells and nuclei in that group. Unspecified refers to 1,086,806 profiles without a recorded sampling site. All have a named cell type. BAL, bronchoalveolar lavage. CSF, cerebrospinal fluid.",
)
result(
    "F1",
    "跨系统多组学资源和细胞图谱",
    "数据涵盖哪些组织和组学？",
    "3,151 条登记涉及 25 类测量。260 个单细胞或单核项目中，23,031,807 条高置信度表达谱来自 240 个来源组，覆盖 33 个细胞大类、258 个亚群。94 个取材名称归入 33 类标本。",
    "Human inflammation atlas across tissues and assays",
)
result(
    "S1",
    "六个主要细胞谱系的亚群",
    "细胞大类内部包括哪些命名亚群？",
    "T 细胞、单核及巨噬细胞、B 细胞、上皮、成纤维及内皮细胞分别含 16、17、14、26、19、10 个簇。完整图册保留全部 258 个簇。",
    "Within-lineage maps of six abundant cell populations",
)
add(
    "F2A",
    "landscape/lineage.tsv",
    "All 85 programs ordered by average linkage of their expression profiles across 33 classes. Each mean uses profiles with at least 80% of the program genes measured, weighted by the eligible count within each subtype. The color represents the row z score clipped at ±2. Selected programs and representative genes are labeled. Bold labels denote cross-system increases. The full landscape shows every name and all 258 subtypes. MNP, mononuclear phagocytes restricted here to monocytes and macrophages.",
)
add(
    "F2B",
    "landscape/tissue.tsv",
    "Of 56 disease and site combinations with repeated sources, 15 had at least three significant programs and appear here. Red indicates repeated increases, blue repeated decreases. Gray indicates an unavailable test. All tests appear in the full landscape. UC gut denotes a sample with unspecified gut segment.",
    "Directional partial conjunction, BH",
    "Same direction required in at least two source groups within diagnosis and site. White denotes q ≥ 0.05. Signed −log10 q is capped at 6.",
)
add(
    "F2C",
    "landscape/pan.tsv",
    "Eleven of 77 testable programs met the cross-system criterion. The horizontal axis counts distinct disease and site combinations with repeated increases. The q values test the cross-system criterion.",
    "Nested partial conjunction, BH",
    "Three diseases, three systems and two anatomical regions required in a common direction, adjusted across 77 tests.",
)
add(
    "F2D",
    "landscape/recurrence.tsv",
    "Ten significant donor-level program and cell type combinations among 3,034 tests. C1QA+ denotes complement-rich macrophages. CDKN1C+ denotes nonclassical monocytes. C1q / ECM, complement and matrix remodeling.",
    "Directional partial conjunction, BH",
    "Recurrence must meet both the disease and source criteria. Dashed line at q = 0.05. See S18 for cohort and donor estimates.",
)
result(
    "F2",
    "跨疾病共享反应和细胞定位",
    "哪些转录程序在不同系统复现？",
    "85 个程序中，77 个可做组织跨系统检验，11 个通过。Interferon response 和 S100 inflammatory response 各在 14 个疾病与部位组合重复升高。供者级细胞检验有 4 个程序通过，涉及 10 个程序与细胞组合。",
    "Cross-disease recurrence of transcriptional programs",
)
for name, data in [("panels", panels), ("stats", stats), ("results", results)]:
    pd.DataFrame(data).to_csv("landscape/" + name + ".tsv", sep="\t", index=False)
