"""S357 prespecified donor contrasts. Public study descriptions only."""


def model(study, contrast, disease, site, control, case, reference, preparation, exposure, caveat):
    spec = dict(project=study, contrast=contrast, disease=disease, site=site, control=control)
    for k, v in zip(
        ("case_definition", "control_definition", "preparation", "exposure", "caveat"),
        (case, reference, preparation, exposure, caveat),
    ):
        spec[k], spec[k + "_zh"] = v
    return spec


UNKNOWN = ("Treatment status not established for this comparison", "未按治疗状态分层")
REVIEWED = {
    42: model(
        "GSE136831",
        "x042_016_group0",
        "COPD",
        "Lung",
        "study",
        ("COPD", "慢阻肺"),
        ("Lung study controls", "肺组织研究对照"),
        ("Whole-lung dissociates", "全肺组织解离细胞"),
        UNKNOWN,
        (
            "Excludes the IPF group. The control label does not establish healthy status.",
            "排除肺纤维化组。原始对照标签未明确为健康人。",
        ),
    ),
    80: model(
        "GSE168191",
        "c46_80_0",
        "COPD",
        "Lung",
        "healthy",
        ("COPD", "慢阻肺"),
        ("Healthy donors", "健康供者"),
        ("Peripheral lung", "外周肺组织"),
        UNKNOWN,
        (
            "Peripheral lung only. Proximal airway epithelium excluded.",
            "仅纳入外周肺组织，排除近端气道上皮。",
        ),
    ),
    233: model(
        "GSE279570",
        "c46_233_0",
        "COPD",
        "Lung",
        "study",
        ("Mild or moderate COPD", "轻中度慢阻肺"),
        ("Age-matched study controls", "年龄匹配的研究对照"),
        ("Lung tissue", "肺组织"),
        UNKNOWN,
        (
            "Age matching described by the study. No paired model or age covariate.",
            "原研究按年龄匹配，模型采用非配对设计，未纳入年龄协变量。",
        ),
    ),
    51: model(
        "GSE266616",
        "new51_ileum",
        "CD",
        "Ileum",
        "healthy",
        ("Crohn’s disease", "克罗恩病"),
        ("Healthy individuals without IBD", "无炎症性肠病的健康对照"),
        ("Terminal ileum biopsies pooled within each donor", "末端回肠活检，按供者汇总"),
        ("Mixed biologic treatment status", "包含不同生物制剂治疗状态"),
        (
            "Includes inflamed, adjacent and non-inflamed biopsies. Not a lesion-specific contrast.",
            "含炎症区、邻近区和非炎症区活检，比较的是疾病分组。",
        ),
    ),
    125: model(
        "GSE268626",
        "c46_125_0",
        "CD",
        "Blood",
        "healthy",
        (
            "Newly diagnosed Crohn’s disease with endoscopically active disease",
            "初诊且内镜下活动的克罗恩病",
        ),
        ("Healthy controls", "健康对照"),
        ("Isolated peripheral blood monocytes", "分离的外周血单核细胞"),
        ("Treatment-naive cases", "病例组尚未接受治疗"),
        (
            "Excludes the ulcerative colitis arm. Monocyte-enriched preparation, not whole blood.",
            "排除溃疡性结肠炎组。样本为分离的单核细胞，不能代表全血。",
        ),
    ),
    249: model(
        "GSE171213",
        "x249_099_dx0801",
        "Perio",
        "Periodontal tissue",
        "healthy",
        ("Severe chronic periodontitis (PD)", "重度慢性牙周炎（PD）"),
        ("Clinically healthy controls (HC)", "临床健康对照（HC）"),
        ("Periodontal tissue", "牙周组织"),
        (
            "PD arm only, excluding all three post-treatment samples (PDT)",
            "PD 组，排除全部 3 份治疗后样本（PDT）",
        ),
        (
            "Periodontal tissue was not restricted to a verified gingival subset.",
            "原研究标注为牙周组织，无法限定为牙龈。",
        ),
    ),
    179: model(
        "GSE249793",
        "c46_179_1",
        "HS",
        "Skin",
        "healthy",
        ("Hidradenitis suppurativa lesions", "化脓性汗腺炎皮损"),
        ("Healthy skin", "健康皮肤"),
        ("Sorted CD3-negative skin cells", "分选的皮肤 CD3 阴性细胞"),
        UNKNOWN,
        (
            "Lesional skin only for cases. Matched blood samples excluded.",
            "病例组仅纳入皮损，排除配对血液样本。",
        ),
    ),
    253: model(
        "GSE175453",
        "x253_102_dx0901",
        "Sepsis",
        "Blood",
        "healthy",
        ("Late sepsis, days 14–21", "脓毒症后第 14–21 天"),
        ("Healthy subjects", "健康对照"),
        (
            "CITE-seq RNA from mixed myeloid-enriched blood and Ficoll-enriched PBMCs",
            "髓系细胞富集血样与 Ficoll 富集的外周血单个核细胞混合样本，取 CITE-seq 的 RNA 数据",
        ),
        UNKNOWN,
        (
            "Late samples combine recovery trajectories. This comparison cannot describe the acute phase.",
            "晚期样本包含不同恢复轨迹，不能代表急性期。",
        ),
    ),
}
