"""Map submitted human cell labels to HiMOHub lineages. No expression is used here."""

from pathlib import Path
from functools import lru_cache
import os
import csv
import gzip
import re

HERE = Path(__file__).resolve().parent
OLD = (
    Path(os.environ.get("HIMOHUB_PROJECT_ROOT") or HERE.parents[1]).expanduser().resolve()
    / "cohort_inventory"
)
with (HERE / "major.tsv").open() as f:
    rows = list(csv.DictReader(f, delimiter="\t"))
LABEL = {r["lineage"]: r["label"] for r in rows}
LABEL["Other"] = "Unresolved"
MAJOR = {r["lineage"]: tuple(r["genes"].split("|")) for r in rows}


def normalize(label):
    return re.sub(r"\s+", " ", str(label).strip().casefold().replace("_", " ").replace("–", "-"))


SPECIAL = {
    "cl 0000057": "Fibroblast",
    "be cell": "B",
    "hepatic pit cell": "NK",
    "vascular leptomeningeal cell": "Fibroblast",
    "follicular dendritic cell": "Fibroblast",
    "mesangial cell": "Mural",
    "mac": "MonoMac",
    "sm": "Mural",
    "per": "Mural",
    "fib": "Fibroblast",
    "nktcell": "T",
    "mature nk t cell": "T",
    "dnt": "T",
    "stem cells mki67+": "Epithelial",
    "ta": "Epithelial",
    "neuroblast (sensu vertebrata)": "Neuron",
    "type b pancreatic cell": "Epithelial",
    "progenitor cell of endocrine pancreas": "Epithelial",
    "serous": "Epithelial",
    "mercel": "Epithelial",
    "mucous": "Epithelial",
    "secretory": "Epithelial",
    "nec": "Epithelial",
    "pnec": "Epithelial",
    "spink2+ cells": "HSPC",
    "pec": "Epithelial",
    "cnt": "Epithelial",
    "ic": "Epithelial",
    "pt": "Epithelial",
    "tal": "Epithelial",
    "dct": "Epithelial",
    "dtl": "Epithelial",
    "atl": "Epithelial",
    "vsm/p": "Mural",
    "pc": "Other",
    "mdc": "Other",
    "lc": "Other",
    "b/plasma": "Other",
    "b plasma": "Other",
    "pulmonary neuroendocrine cell": "Epithelial",
    "intraepithelial lymphocyte": "Other",
    "mercel/glial": "Other",
    "microglia macrophages": "Other",
    "cycmnp": "Other",
    "t and nk": "Other",
    "mast-c": "Mast",
    "cops": "OPC",
    "imolgs": "Oligodendrocyte",
    "glia": "Glia",
    "exc": "Neuron",
    "inh": "Neuron",
    "ast": "Astrocyte",
    "oli": "Oligodendrocyte",
}
AMBIG = re.compile(
    r"t/nk|nkc/t|ilc/nk|germinal centre/plasmablast|microglia.*macrophage|"
    r"(^|\b)(unknown|unassigned|unsorted|doublets?|multiplets?|malignant|mixed|ambient)(\b|$)"
)
PATTERNS = [
    (
        "HSPC",
        r"hematopoietic stem|hspcs?\b|^hscs?$|precursors \(hsc|basophil mast progenitor|megakaryocyte-erythroid progenitor|common (?:myeloid|lymphoid) progenitor",
    ),
    ("Mast", r"\bmast\b"),
    ("Basophil", r"basophil"),
    ("Eosinophil", r"eosinophil"),
    ("Neutrophil", r"neutrophil|\bpmns?\b"),
    ("Platelet", r"platelet|megakaryocyte|thrombocyte"),
    ("Erythroid", r"erythro|reticulocyte|^rbcs?$"),
    ("Microglia", r"microgli"),
    ("Astrocyte", r"astrocy"),
    ("OPC", r"\bopcs?\b|oligodendrocyte (?:precursor|progenitor)"),
    ("Oligodendrocyte", r"oligodendro|^oligo\d*$"),
    ("Glia", r"schwann|glial|^glia$"),
    ("Neuron", r"neuron|gabaergic|glutamatergic"),
    ("Adipocyte", r"\badipocyte"),
    ("Odontoblast", r"odontoblast"),
    ("Chondrocyte", r"chondrocyte"),
    ("Cardiomyocyte", r"cardiomyocyte|cardiac muscle"),
    ("Stellate", r"stellate"),
    ("Cholangiocyte", r"cholangiocyte"),
    ("Hepatocyte", r"hepatocyte|(?:central|inter|portal)hep\b"),
    ("Melanocyte", r"melanocyte"),
    ("Mesothelial", r"mesotheli"),
    ("Fibroblast", r"fibroblast|\b(?:myo)?fibro\b|fibrocyte|synoviocyte"),
    ("Mural", r"smooth ?muscle|\bv?smcs?\b|pericyte|\bmural\b"),
    (
        "Endothelial",
        r"endotheli|^(?:ec|lec|vec|ve|endo|arterial|artery|capillary|lymphatic|venule|bronchial vessel|postcapillary venule|portalendo|cvlsecs)\b",
    ),
    ("DC", r"dendritic|langerhans|\b(?:mo|mig|c|p)?dc[123]?s?\b|^lc[123]$"),
    (
        "MonoMac",
        r"macrophage|monocyte|^mono\b|\bmono$|\bmac\d*\b|kupffer|^infmono$|^(?:moam|tram)-\d$",
    ),
    ("Plasma", r"plasma ?(?:blasts?|cells?)?\b|antibody secreting"),
    ("ILC", r"innate lymphoid|\bilc[123]?s?\b"),
    ("NK", r"\bnk[12]?\b|natural killer"),
    ("B", r"\bb[ -]cells?\b|^b\b|\b(?:atypical|memory|naive) b\b"),
    (
        "T",
        r"\bt[ -](?:cells?|lymphocytes?|helper|follicular|regulatory|cytotoxic)\b|\bt$|\b(?:cd4|cd8|mait|treg|gd ?t|tfh|tscm)\b|thymocyte|^cd8aa|^(?:ctl(?:-c|em|ex)|cmTreg|etreg\d+|tet|tc [12]|tc|th|tn|tcm|trm-c|trm\d|tmm\d)$".casefold(),
    ),
    (
        "Epithelial",
        r"keratinocyte|epithel|epidermis|goblet|paneth|duct|myoepi|acinar|acini|secretory|glandular|salivary|sebaceous|merkel|sweat|^club\b|^at(?:[12]|i|ii)\b|alveolar|at2\b|ionocyte|podocyte|hillock|tuft|mucous|mucus|serous|brush cell|gip cell|peptic|parietal cell|foveolar|m cell of gut|basal|basaloid|ciliated|deuterosomal|enterocyte|entero(?:endocrine|chromaffin)|colonocyte|crypt|olfm4|transit amplifying|\b(?:muc5ac|muc5b|krt5|scgb3a2|epcam)\b",
    ),
]
RULES = [(k, re.compile(p)) for k, p in PATTERNS]


@lru_cache(32768)
def major(source_label):
    if source_label in LABEL:
        return source_label
    if source_label == "B_Plasma":
        return "Plasma"
    raw = normalize(source_label)
    if raw in SPECIAL:
        return SPECIAL[raw]
    if " / " in raw:
        parts = {major(s) for s in raw.split(" / ")}
        return parts.pop() if len(parts) == 1 else "Other"
    if AMBIG.search(raw):
        return "Other"
    for k, rule in RULES:
        if rule.search(raw):
            return k
    return "Other"


def write():
    labels = set()
    for path, key in [
        ("matrix/author_labels.tsv.gz", "label"),
        ("inventory/obs_profiles.tsv.gz", "cell_type"),
    ]:
        with gzip.open(OLD / path, "rt") as f:
            for row in csv.DictReader(f, delimiter="\t"):
                if row[key].strip():
                    labels.add(row[key])
    with (HERE / "aliases.tsv").open("w") as f:
        out = csv.writer(f, delimiter="\t", lineterminator="\n")
        out.writerow(["source_label", "lineage", "label"])
        for alias in sorted(labels):
            out.writerow([alias, major(alias), LABEL[major(alias)]])


if __name__ == "__main__":
    write()
