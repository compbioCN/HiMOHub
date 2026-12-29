"""Contrast-level lookup of the public single-cell donor models.

Read-only. The anatomical and diagnostic filters describe the *comparison*,
not the study directory. No effect, denominator or significance is refitted.
"""

from collections import defaultdict
import csv
from functools import lru_cache
import io
import json
from pathlib import Path
import re
from urllib.parse import urlencode
from zipfile import ZipFile

import numpy as np


ROOT = Path(__file__).resolve().parents[2]
DONORS = ROOT / "single_cell/donors"

# Exact released arm names. In particular PD in GSE244515 (study 56) means
# periodontitis, and project 25's parent disease code is not the case disease.
_ARM = {
    "01.01": ["rheumatoid arthritis", "ACPA+ early rheumatoid arthritis", "RA-ILD patient"],
    "01.02": ["systemic lupus erythematosus", "pediatric SLE donor"],
    "01.04": ["Sjögren disease", "SjD"],
    "01.05": ["Systemic sclerosis", "SSc-ILD"],
    "01.07": ["Juvenile dermatomyositis"],
    "01.11": ["Active SJIA"],
    "01.12": ["individuals with ANCA-associated glomerulonephritis"],
    "02.01": [
        "Crohn's Disease",
        "CD",
        "Crohn disease",
        "Crohn disease · inflamed",
        "Crohn disease post-treatment",
    ],
    "02.02": ["Ulcerative colitis", "Ulcerative colitis post-treatment"],
    "02.06": ["NASH", "NASH with cirrhosis", "NASH w/o cirrhosis"],
    "02.09": ["Coeliac"],
    "03.02": ["COPD", "patients with emphysematous COPD", "patients with nonemphysematous COPD"],
    "03.03": ["IPF", "Stable IPF", "Progressive IPF"],
    "03.04": ["Cystic fibrosis"],
    "03.05": ["Chronic rhinitis"],
    "04.01": [
        "Multiple sclerosis",
        "MS",
        "MS periplaque white matter",
        "chronic active MS lesion edge",
        "chronic inactive MS lesion edge",
        "relapsing-remitting multiple sclerosis",
        "primary progressive multiple sclerosis",
    ],
    "04.03": ["Alzheimer disease"],
    "04.04": ["Parkinson disease"],
    "05.01": ["Atherosclerotic cardiovascular disease", "Atherosclerosis"],
    "06.01": ["Psoriasis"],
    "06.02": ["Atopic dermatitis"],
    "06.03": ["progressive non-segmental vitiligo"],
    "06.06": ["Hidradenitis suppurativa"],
    "07.05": ["Endometriosis"],
    "08.01": ["Periodontitis", "patient with PD without DM", "patients with PDDM"],
    "09.01": ["Sepsis", "Sepsis · T6", "septic shock secondary to acute cholangitis"],
    # Not a single coded diagnosis. These are still searchable in the full library.
    "": [
        "ACPA+ at risk",
        "undifferentiated arthritis",
        "Post-COVID-19",
        "Prurigo nodularis",
        "inflamed",
        "pulmonary emphysema",
        "MASLD / MASH",
    ],
}
ARM = {label.casefold(): dx for dx, labels in _ARM.items() for label in labels}

# Only adjudicated study/arm pairs may use cohort context. All reported
# diagnoses in studies 30–32 include SLE, some with other conditions.
COHORT = {
    **{(j, case): "01.02" for j in (30, 31, 32) for case in ("M3", "D28")},
    (72, "Baseline · Lesional"): "06.01",
    (72, "Lesional · Month 7 after risankizumab"): "06.01",
    (74, "PBO · Week 6"): "01.05",
    (74, "TOFA · Week 6"): "01.05",
    (248, "Baseline · Lesional"): "06.01",
    (248, "Lesional · Day 14"): "06.01",
    (248, "Lesional · Day 3"): "06.01",
    (254, "Adalimumab · post"): "01.01",
}
CONTROLS = {
    "healthy control",
    "healthy controls",
    "healthy",
    "healthy donor",
    "control",
    "study controls",
    "study control",
    "normal",
    "control white matter",
}
OTHER_REF = {
    "Non-COVID-19": "",
    "ACPA+ at risk": "",
    "COPD": "03.02",
    "Ab-mediated IDD": "",
    "osteoarthritis": "",
    "IPF": "03.03",
    "NAFLD": "",
    "rheumatoid arthritis": "01.01",
    "Crohn's Disease": "02.01",
    "Atopic dermatitis": "06.02",
    "acute cholangitis": "",
}
ACTIVITY_REF = {
    "Crohn disease · uninflamed",
    "patients with emphysematous COPD",
    "patient with PD without DM",
    "Progressive IPF",
    "Baseline · Non-lesional",
    "NASH w/o cirrhosis",
    "Inactive SJIA",
    "primary progressive multiple sclerosis",
    "non-inflamed",
}
TREATMENT_REF = {
    "Crohn disease baseline",
    "Ulcerative colitis baseline",
    "TOFA · Baseline",
    "Adalimumab · baseline",
    "Lesional · Baseline",
}
FOLLOWUP_REF = {"Base", "PBO · Baseline", "Sepsis · T0"}


def _category(ref, dx):
    if ref.casefold() in CONTROLS:
        return "control", ""
    if ref in OTHER_REF:
        return "disease", OTHER_REF[ref]
    if ref in ACTIVITY_REF:
        return "activity", dx
    if ref in TREATMENT_REF:
        return "treatment", dx
    if ref in FOLLOWUP_REF:
        return "followup", dx
    raise ValueError("Unreviewed reference group")


# Anatomical resolution of immune atlas program contexts. Rectum, colon and ileum
# remain distinct. Neither total blood nor isolated leukocytes imply PBMC.
_SITE = {
    "Blood": ["blood"],
    "Leukocytes": ["white blood cells"],
    "PBMC": ["PBMC"],
    "Skin": ["skin", "skin of body"],
    "Lung": ["lung", "alveolus of lung", "lung parenchyma"],
    "Ileum": [
        "ileum",
        "ileum lamina propria",
        "ileal epithelium",
        "ileal mucosa",
        "Terminal Ileum",
    ],
    "Colon": [
        "colon",
        "Ascending Colon",
        "Descending Colon",
        "mucosa of sigmoid colon",
        "colonic epithelium",
        "Sigmoid",
    ],
    "Rectum": ["Rectum"],
    "Duodenum": ["duodenum"],
    "Liver": ["liver"],
    "Synovium": ["synovial membrane", "synovium"],
    "Synovial_fluid": ["synovial fluid"],
    "Cortex": ["dorsolateral prefrontal cortex"],
    "CSF": ["CSF"],
    "Brain": ["brain"],
    "Endometrium": ["endometrium"],
    "Kidney": ["kidney"],
    "Heart": ["heart left ventricle"],
    "Salivary": ["labial gland"],
    "Gingiva": ["gingiva"],
    "Periodontium": ["periodontal tissue"],
    "Nose": ["nose"],
    "Bronchus": ["bronchus"],
}
TISSUE = {t: site for site, values in _SITE.items() for t in values}
SITES = set(_SITE) | {
    "Airway_epithelium",
    "Bladder",
    "Intestine_unspecified",
    "Muscle",
    "Oral_mucosa",
    "Pulp",
    "Sputum",
    "Tubulointerstitium",
    "White_matter",
}
MEASURES = ("effect", "lo", "hi", "p", "q")


def _url(study, key):
    return "/study?" + urlencode(dict(id=study, tab="genes", model=key))


@lru_cache(maxsize=1)
def diseases():
    cat = json.loads((ROOT / "backend/index/catalog.json").read_bytes())
    return {row["disease_id"]: row["label"] for row in cat["diseases"]}


def _table(archive, name):
    with archive.open(name) as f:
        yield from csv.DictReader(io.TextIOWrapper(f, encoding="utf-8"), delimiter="\t")


def _metadata(c):
    i, case, ref, tissue = int(c["id"]), c["case"], c["reference"], c["tissue"]
    if (i, case) in COHORT:
        dx, basis = COHORT[i, case], "cohort"
    else:
        dx = ARM[case.casefold()]
        basis = "arm" if dx else "unspecified"
    category, ref_dx = _category(ref, dx)
    site = TISSUE[tissue]
    if i == 43 and ref == "Control white matter" and "white matter" in case:
        site = "White_matter"
    paired = bool(int(c["paired"]))
    return dict(
        id=i,
        cid=c["contrast"],
        dx=dx,
        disease=diseases().get(dx, ""),
        ref_dx=ref_dx,
        ref_disease=diseases().get(ref_dx, ""),
        category=category,
        diagnosis_basis=basis,
        site=site,
        evidence=c["source"],
        note=c["note"],
        unit="donor pair" if paired else "donor",
    )


@lru_cache(maxsize=1)
def _catalog():
    """Bind each model to its exact comparison and fail closed on release drift."""
    grouped = defaultdict(list)
    with ZipFile(DONORS / "clinical_groups.zip") as archive:
        summaries = list(_table(archive, "comparisons.tsv"))
        primary = set()
        for row in summaries:
            if re.fullmatch(r"Step [0-9]+ donor comparison", row["source"]):
                row["source"] = "Primary donor comparison"
            if row["source"] == "Primary donor comparison":
                primary.add(row["contrast"])
        for m in _table(archive, "genes.tsv"):
            for key in ("idx", "n_case", "n_ref", "n_donors", "genes", "hits", "profiles"):
                m[key] = int(m[key])
            for key in ("paired", "small"):
                m[key] = {"True": True, "False": False}[m[key]]
            if re.fullmatch(r"Step [0-9]+", m["tier"]):
                if m["key"].rsplit("__", 1)[0] not in primary:
                    raise ValueError("Inconsistent primary donor evidence")
                m["tier"] = "Primary"
            grouped[m["key"].rsplit("__", 1)[0]].append(m)
    models, coverage = {}, []
    for c in summaries:
        meta = _metadata(c)
        items = grouped.pop(meta["cid"])
        if len(items) != int(c["models"]):
            raise ValueError("Inconsistent model count")
        for m in items:
            if (m["project"], m["case"], m["ref"], m["tissue"], m["mode"], m["paired"]) != (
                c["project"],
                c["case"],
                c["reference"],
                c["tissue"],
                c["modality"],
                bool(int(c["paired"])),
            ):
                raise ValueError("Mismatched model and comparison")
            m.update(meta)
            m["url"] = _url(m["id"], m["key"])
            models[m["key"]] = m
        (total,) = (m for m in items if m["level"] == "all")
        n1, n2 = int(c["case_donors"]), int(c["reference_donors"])
        coverage.append(
            dict(
                meta,
                project=total["project"],
                key=total["key"],
                source=total["source"],
                case=c["case"],
                ref=c["reference"],
                tissue=c["tissue"],
                mode=total["mode"],
                paired=total["paired"],
                n_case=n1,
                n_ref=n2,
                n_donors=n1 if total["paired"] else n1 + n2,
                model_n_case=total["n_case"],
                model_n_ref=total["n_ref"],
                model_n_donors=total["n_donors"],
                models=len(items),
                url=total["url"],
            )
        )
    keys = json.loads((DONORS / "keys.json").read_bytes())
    if grouped or set(keys) != set(models) or len(keys) != len(models):
        raise ValueError("Unmatched public donor models")
    return coverage, tuple(models[k] for k in keys)


@lru_cache(maxsize=1)
def _effects():
    genes = json.loads((DONORS / "genes.json").read_bytes())
    return (
        genes,
        *(
            np.load(DONORS / (name + ".npy"), mmap_mode="r", allow_pickle=False)
            for name in ("offset", "index", "values")
        ),
    )


def _filters(dx, site):
    dx, site = dx.strip(), site.strip()
    if dx and dx not in diseases():
        raise ValueError("Unknown disease code")
    if site and site not in SITES:
        raise ValueError("Unknown anatomical site")
    return dx, site


def catalog(dx="", site=""):
    """Copy of matching model metadata (including per-model n and deep link)."""
    dx, site = _filters(dx, site)
    return [
        m.copy()
        for m in _catalog()[1]
        if (not dx or dx == m["dx"]) and (not site or site == m["site"])
    ]


def query(dx="", site="", gene=""):
    """Empty gene lists available comparisons. Empty filters explicitly select all.

    dx always designates the first arm. ref_dx records a coded comparator;
    switching diagnoses never flips an effect or relabels the reference.
    """
    dx, site = _filters(dx, site)
    gene = gene.strip().upper()
    if gene and not re.fullmatch(r"[A-Z0-9_.-]{1,60}", gene):
        raise ValueError("Invalid gene symbol")
    comparisons, models = _catalog()
    coverage = [
        c.copy()
        for c in comparisons
        if (not dx or dx == c["dx"]) and (not site or site == c["site"])
    ]
    allowed = {c["cid"] for c in coverage}
    rows = []
    if gene and allowed:
        genes, offsets, index, values = _effects()
        if gene in genes:
            j = genes[gene]
            a, b = offsets[j : j + 2]
            suffix = "&" + urlencode({"gene": gene})
            for k, value in zip(index[a:b], values[a:b]):
                m = models[k]
                if m["cid"] in allowed:
                    rows.append(
                        dict(
                            m,
                            **dict(zip(MEASURES, value.tolist())),
                            gene=gene,
                            url=m["url"] + suffix,
                        )
                    )
            rows.sort(key=lambda m: (m["q"], m["p"]))
    status = (
        "no_model" if not coverage else "coverage" if not gene else "ok" if rows else "not_tested"
    )
    return dict(
        dx=dx,
        site=site,
        gene=gene,
        status=status,
        coverage=coverage,
        rows=rows,
        projects=len({c["id"] for c in coverage}),
        contrasts=len(coverage),
        models=sum(c["models"] for c in coverage),
    )
