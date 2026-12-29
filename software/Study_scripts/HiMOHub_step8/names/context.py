"""Tissue recognition for lineage checking and anatomy-dependent subtype names."""

import re
from functools import lru_cache

LUNG = r"\b(?:lung|pulmonary|parenchyma|bronch\w*|alveol\w*|bal|balf|trache\w*|sputum)\b"
AIRWAY = LUNG + r"|airway|nasal|sinus(?!oid)|nose|respirator|bronch|turbinate"
ORAL = r"gingiv|periodont|dental|teeth|tooth|pulp|buccal|oral |^oral$|oral mucosa|salivary|parotid|labial|submandibular|tongue|palate"
GUT = r"intestin|small bowel|appendix|duoden|stomach|gastric|pylor|colon|ileal|ileum|jejun|rectum|rectal|sigmoid|ca?ecum|anorect|uberon.000(?:0059|2108)|^ti$|^r$"
SKIN = r"\bskin|epiderm|dermis|cutaneous|blister|hair follicle"
LIVER = r"liver|hepat|biliary|bile duct|gallbladder"
CNS = r"brain|cerebr|cortex|substantia nigra|meninges|cerebell|hippocamp|white matter|gr[ae]y matter|\bcns\b|spinal cord|retina|frontal lobe|entorhinal|amygdala|striatum|putamen"
JOINT = r"synov|enthesis|cartil|joint|menisc|articular"
GLAND = r"gland|parotid|salivar|labial|submandibular|pancrea|lacrimal|breast|mammary"
REGEX = {
    "lung": LUNG,
    "airway": AIRWAY,
    "oral": ORAL,
    "gut": GUT,
    "skin": SKIN,
    "liver": LIVER,
    "cns": CNS,
    "joint": JOINT,
    "gland": GLAND,
    "bone": JOINT + "|bone|marrow|" + ORAL,
    "squamous": SKIN + "|esophag|" + ORAL,
    "kidney": r"kidney|renal|nephro|glomerul",
    "thymus": r"thym",
    "pancreas": "pancrea",
    "uterus": r"uterus|uterine|endometri|myometri|decidua",
    "heart": r"\bheart\b|ventric\w*|myocard|atrium|atrial|cardiac",
    "fat": r"adipose|adipos\w+|adipocyt|\bvat\b|\bfat\b",
    "blood": r"\bblood\b|\bpbmcs?\b|buffy coat|bmmc|marrow",
    "lymph": r"lymph node|tonsil|spleen|\bcsf\b|cerebrospinal fluid",
    "vessel": r"artery|arterial|aorta|vessel|plaque|carotid|vein",
    "cartilage": r"cartil|auricl|\bear\b|trachea|bronch|nasal|nose",
    "serosa": r"periton|pleura|effusion|ascite|\bomentum\b|pericard|mesent",
}
# Avoid a generic cortical match in kidney, adrenal, and bone samples.
RE = {k: re.compile(v) for k, v in REGEX.items()}


@lru_cache(4096)
def tissues(tissue):
    t = str(tissue).lower().replace("_", " ").strip()
    hit = {k for k, v in RE.items() if v.search(t)}
    if "kidney" in hit or "adrenal" in t or "bone cortex" in t:
        hit.discard("cns")
    return frozenset(hit)


# Restrictions for anatomically specific predictions. A missing site stays eligible.
ALLOW = {
    "Astrocyte": {"cns"},
    "Oligodendrocyte": {"cns"},
    "OPC": {"cns"},
    "Microglia": {"cns"},
    "Cardiomyocyte": {"heart"},
    "Cholangiocyte": {"liver"},
    "Hepatocyte": {"liver"},
    "Stellate": {"liver", "pancreas"},
    "Odontoblast": {"oral"},
    "Chondrocyte": {"joint", "cartilage"},
    "Adipocyte": {"fat", "skin", "gland", "heart", "vessel", "joint", "serosa", "oral", "bone"},
    "Melanocyte": {"skin", "oral", "squamous", "airway", "cns"},
    "Mesothelial": {"serosa", "lung", "liver", "heart", "fat", "gut", "uterus"},
}


@lru_cache(32768)
def compatible(lineage, tissue):
    t = tissues(tissue)
    if not t:
        return True
    if lineage in ALLOW:
        return bool(t & ALLOW[lineage])
    if lineage in {"Neuron", "Glia", "Epithelial", "Mural", "Endothelial", "Fibroblast"} and t <= {
        "blood",
        "lymph",
    }:
        return False
    return True
