"""Explicit, reviewable contrast identifiers. Never infer disease from project membership alone."""

import re
import unicodedata

# Each leaf corresponds to one exact specimen type in the registered region table.
# Omit inferred tissue sites, time points, unlabelled strata and response-only designs.
TARGETS = {
    "Asthma": {
        "Airway epithelium": ("137716_GPL13534", "85566_GPL13534"),
        "Airway fibroblasts": ("157651_GPL13534_Airway",),
        "Parenchymal fibroblasts": ("157651_GPL13534_Parenchymal",),
        "Bronchus": ("104471_GPL13534_bronch",),
        "Nasal samples": ("104471_GPL13534_Nasal",),
        "Nasal epithelium": ("109446_GPL13534", "52074_GPL13534"),
        "PBMC": ("104471_GPL13534_PBMC", "40576_GPL13534"),
        "Sputum": ("148000_GPL13534_asthma",),
    },
    "COPD": {
        "Airway fibroblasts": ("111396_GPL13534_Airway",),
        "Parenchymal fibroblasts": ("111396_GPL13534_Parenchymal",),
        "Lung tissue": ("63704_GPL13534",),
        "Lung parenchyma": ("92511_GPL13534",),
        "PBMC": ("118468_GPL13534",),
        "Sputum": ("148000_GPL13534_COPD",),
    },
    "SjD": {
        "Salivary gland": ("166373_GPL13534", "166373_GPL21145"),
        "Monocytes": ("146116_GPL23976",),
    },
    "SLE": {
        "PBMC": ("82218_GPL13534_SLE",),
        "Blood B cells": ("179801_GPL21145",),
        "Keratinocytes": ("198972_GPL21145",),
        "Monocytes": ("110607_GPL13534_CD14", "59250_GPL13534_CD14"),
        "B cells": ("110607_GPL13534_CD19", "59250_GPL13534_CD19"),
        "CD4 T cells": ("110607_GPL13534_CD4", "59250_GPL13534_CD4"),
        "CD8 T cells": ("123003_GPL23976",),
        "Granulocytes": ("110607_GPL13534_GR",),
        "Memory T cells": ("59250_GPL13534_Tmem",),
        "Naive T cells": ("59250_GPL13534_Tnaive",),
        "Regulatory T cells": ("59250_GPL13534_Treg",),
    },
    "SLE+LN": {"PBMC": ("82218_GPL13534_SLE_LN",)},
    "RA": {
        "PBMC": ("111942_GPL13534",),
        "PBMC CD3 T cells": ("164468_GPL21145_PBMC",),
        "PBL": ("42861_GPL13534",),
        "Synovial CD3 T cells": ("164468_GPL21145_synovium",),
        "Synovial fibroblasts": ("46650_GPL13534",),
        "Monocytes": ("121192_GPL13534_cell0",),
        "Naive CD4 T cells": ("121192_GPL13534_cell1",),
        "Memory CD4 T cells": ("121192_GPL13534_cell2",),
        "B cells": ("87095_GPL13534",),
    },
    "Perio": {"Gingiva": ("173081_GPL21145", "267170_GPL21145"), "Oral swab": ("53849_GPL13534",)},
    "Gingivitis": {"Gingiva": ("173081_GPL21145_gingivitis",)},
    "CD": {
        "Colon": ("32146_GPL13534_CD", "42921_GPL13534_CD"),
        "Ileum": ("135905_GPL21145",),
        "Peripheral blood": ("32148_GPL13534_CD",),
        "Mesenteric adipose stem cells": ("217124_GPL21145",),
    },
    "UC": {
        "Colon": ("32146_GPL13534_UC", "42921_GPL13534_UC"),
        "Peripheral blood": ("32148_GPL13534_UC",),
    },
    "PsO": {"Skin": ("73894_GPL13534",), "Peripheral blood": ("200376_GPL23976_PsO",)},
    "AtD": {"PBMC": ("152084_GPL13534",)},
    "PsA": {"Peripheral blood": ("200376_GPL23976_PsA",)},
    "MS": {
        "Peripheral blood": ("106648_GPL13534",),
        "Frontal white matter": ("40360_GPL13534",),
        "Anterior brain glia": ("166207_GPL21145",),
    },
    "SSc": {"PBMC": ("117929_GPL13534",)},
    "CeD": {
        "Saliva": ("119078_GPL13534",),
        "Duodenal epithelium": ("84743_GPL13534_Epithelium",),
        "Duodenal leukocytes": ("84743_GPL13534_Leukocytes",),
    },
    "MASH": {"Liver": ("241366_GPL21145",)},
    "ASCVD": {"Whole blood": ("107143_GPL13534",)},
}
# A broad query joins separately labelled strata only. It does not pool measurements.
BROAD = {
    "Airway": ("Airway epithelium", "Airway fibroblasts", "Bronchus"),
    "Blood": (
        "Whole blood",
        "Peripheral blood",
        "PBMC",
        "Blood B cells",
        "PBMC CD3 T cells",
        "PBL",
    ),
    "Nose": ("Nasal samples", "Nasal epithelium"),
    "Lung": ("Lung tissue", "Lung parenchyma", "Parenchymal fibroblasts"),
    "Synovium": ("Synovial CD3 T cells", "Synovial fibroblasts"),
    "Brain": ("Frontal white matter", "Anterior brain glia"),
    "Duodenum": ("Duodenal epithelium", "Duodenal leukocytes"),
    "Intestine": ("Colon", "Ileum", "Duodenal epithelium", "Duodenal leukocytes"),
}
DISEASE_NAMES = {
    "Asthma": "03.01|哮喘",
    "COPD": "03.02|慢阻肺|慢性阻塞性肺疾病|chronic obstructive pulmonary disease",
    "SjD": "01.04|干燥综合征|干燥症|Sjogren|Sjogrens syndrome|Sjogren syndrome|Sjogren disease|Sjogrens disease|Sjogrens|pSS",
    "SLE": "01.02|系统性红斑狼疮|systemic lupus erythematosus|lupus",
    "SLE+LN": "SLE with LN|SLE with lupus nephritis|系统性红斑狼疮伴狼疮性肾炎",
    "RA": "01.01|类风湿关节炎|rheumatoid arthritis",
    "SSc": "01.05|系统性硬化症|systemic sclerosis",
    "Perio": "08.01|牙周炎|periodontitis",
    "Gingivitis": "08.02|牙龈炎",
    "UC": "02.02|溃疡性结肠炎|溃结|ulcerative colitis",
    "CD": "02.01|克罗恩病|克罗恩|crohn disease|crohns disease|crohn|crohns",
    "PsO": "06.01|银屑病|psoriasis",
    "AtD": "06.02|特应性皮炎|atopic dermatitis",
    "PsA": "银屑病关节炎|psoriatic arthritis",
    "CeD": "乳糜泻|celiac disease|coeliac disease",
    "MS": "多发性硬化|multiple sclerosis",
    "MASH": "代谢相关脂肪性肝炎",
    "ASCVD": "动脉粥样硬化|atherosclerosis",
}
TISSUE_NAMES = {
    "Airway": "airways|气道",
    "Airway epithelium": "airway epithelial cells|airway epithelial|airway epithelia|气道上皮|气道上皮细胞",
    "Airway fibroblasts": "气道成纤维细胞",
    "Bronchus": "bronch|bronchi|支气管",
    "Nose": "nasal|鼻|鼻腔",
    "Nasal samples": "鼻样本",
    "Nasal epithelium": "鼻上皮|鼻上皮细胞|nasal epithelial cells",
    "Lung": "肺",
    "Lung tissue": "肺组织",
    "Lung parenchyma": "肺实质",
    "Parenchymal fibroblasts": "肺实质成纤维细胞",
    "Sputum": "痰|痰液",
    "Salivary gland": "labial salivary gland|labial gland|salivary glands|唾液腺|唇腺|唇部唾液腺",
    "Saliva": "唾液",
    "Gingiva": "gingival|gingival tissue|gum|gums|牙龈|牙龈组织",
    "Oral swab": "口腔拭子",
    "PBMC": "pbmcs|peripheral blood mononuclear cells|外周血单个核细胞|外周血单核细胞",
    "Blood": "血|血液|血样|外周血|peripheral blood|blood samples",
    "Whole blood": "全血|whole-blood",
    "Blood B cells": "血液B细胞|外周血B细胞",
    "B cells": "B-cells|B细胞|B cell",
    "CD4 T cells": "CD4+ T cells|CD4 T|CD4+ T细胞",
    "CD8 T cells": "CD8+ T cells|CD8 T|CD8+ T细胞",
    "Monocytes": "monocyte|单核细胞",
    "Keratinocytes": "角质形成细胞",
    "Regulatory T cells": "tregs|treg|调节性T细胞",
    "Synovium": "滑膜|synovial membrane|synovial tissue",
    "Synovial CD3 T cells": "滑膜CD3 T细胞|synovium CD3 T",
    "Synovial fibroblasts": "滑膜成纤维细胞|synovial fibroblast",
    "Skin": "皮肤|皮损",
    "Colon": "结肠|结肠黏膜|结肠粘膜|colonic mucosa|colon mucosa|colon biopsy|colonic tissue",
    "Ileum": "回肠|ileal biopsy|ileal mucosa",
    "Intestine": "gut|肠道|肠|intestinal",
    "Brain": "脑",
    "Duodenum": "十二指肠",
    "Liver": "肝|肝脏",
}


def normalize(name):
    if not isinstance(name, str):
        return ""
    x = unicodedata.normalize("NFKD", name.casefold())
    return re.sub(r"[\s_’'-]+", "", "".join(t for t in x if not unicodedata.combining(t)))


def aliases(names, extra):
    result = {normalize(n): n for n in sorted(names)}
    for k, items in extra.items():
        if k not in names:
            raise RuntimeError("Unregistered scope.")
        for alias in items.split("|"):
            result[normalize(alias)] = k
    return result


DISEASES = aliases(set(TARGETS), DISEASE_NAMES)
TISSUES = aliases(set(BROAD) | {k for groups in TARGETS.values() for k in groups}, TISSUE_NAMES)
