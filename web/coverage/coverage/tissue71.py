"""Why a released donor comparison is missing for a bulk program setting.

The query layer remains the single authority for the actual model inventory.
Messages below are curated against the public single-cell coverage manifest and
the retained reference atlas project list. The verification script checks both.
"""

from collections import defaultdict
from functools import lru_cache
import clinical70

# No project, diagnosis, library type or tissue is inferred from a title.
# The tuple of public study numbers is only for verifying the explanations.
NOTES = {
    ("01.01", "PBMC"): (
        "group",
        "The PBMC records lack two linked clinical groups. Blood models are listed separately.",
        (155, 223),
    ),
    ("01.03", "Blood"): ("group", "The blood study lacks two linked clinical groups.", (78,)),
    ("01.04", "Blood"): (
        "different_arm",
        "The blood comparisons follow a lupus cohort. Sjögren syndrome has a separate PBMC model.",
        (30, 31, 32, 59),
    ),
    ("01.05", "Blood"): (
        "different_arm",
        "The blood comparisons follow a lupus cohort. Systemic sclerosis has a separate PBMC model.",
        (30, 31, 32, 66),
    ),
    ("01.06", "Muscle"): (
        "different_site",
        "No muscle donor model. The blood comparison covers juvenile dermatomyositis.",
        (4, 202),
    ),
    ("01.07", "Muscle"): (
        "different_site",
        "The available donor model covers blood in juvenile dermatomyositis.",
        (4,),
    ),
    ("01.07", "Skin"): ("donor", "The skin study lacks linked donor identifiers.", (231,)),
    ("01.08", "PBMC"): (
        "no_project",
        "No Behçet disease project in the current single-cell atlas.",
        (),
    ),
    ("01.11", "Blood"): (
        "different_site",
        "The donor comparison covers isolated PBMCs in juvenile arthritis.",
        (90,),
    ),
    ("02.01", "PBMC"): (
        "different_site",
        "The available blood models do not specify a PBMC comparison.",
        (10, 125),
    ),
    ("02.02", "Ileum"): (
        "different_arm",
        "The ileal treatment comparison covers Crohn disease. Ulcerative colitis has colon and rectum models.",
        (44, 68, 128),
    ),
    ("02.02", "Intestine_unspecified"): (
        "unspecified",
        "Intestinal donor models use named segments. Select a specific segment to view them.",
        (12, 44, 52, 68),
    ),
    ("02.04", "Liver"): (
        "different_site",
        "The atlas project sampled PBMCs and has no liver donor model.",
        (148,),
    ),
    ("03.01", "Airway_epithelium"): (
        "different_site",
        "No asthma donor model for airway epithelium. Lavage samples are a separate specimen type.",
        (97, 149),
    ),
    ("03.01", "Blood"): (
        "donor",
        "The blood studies lack linked donor identifiers or two linked clinical groups.",
        (139, 143, 237),
    ),
    ("03.01", "Bronchus"): (
        "different_site",
        "No bronchial donor model for asthma. Lavage samples are a separate specimen type.",
        (97, 149),
    ),
    ("03.01", "Nose"): (
        "group",
        "The nasal mucosa study lacks two linked clinical groups.",
        (205,),
    ),
    ("03.01", "PBMC"): (
        "donor",
        "The pooled PBMC libraries lack individual donor assignments.",
        (143,),
    ),
    ("03.01", "Sputum"): (
        "different_site",
        "No sputum donor model for asthma. Lavage samples are a separate specimen type.",
        (97, 149),
    ),
    ("03.02", "Blood"): (
        "donor",
        "The blood studies lack individual donor assignments.",
        (132, 143),
    ),
    ("03.02", "Sputum"): (
        "different_site",
        "COPD donor comparisons cover lung and bronchus specimens.",
        (2, 42),
    ),
    ("03.05", "Blood"): (
        "different_site",
        "The rhinitis donor comparison covers nasal tissue.",
        (41,),
    ),
    ("04.01", "Cortex"): (
        "different_arm",
        "The cortical models cover Alzheimer and Parkinson disease. MS brain models are listed separately.",
        (25, 43, 55),
    ),
    ("06.01", "PBMC"): (
        "different_site",
        "The psoriasis blood study profiled sorted γδ T cells. No PBMC-wide donor model is available.",
        (118,),
    ),
    ("07.01", "Tubulointerstitium"): (
        "donor",
        "Kidney studies lack linked donor identifiers or two clinical groups for a tubulointerstitial comparison.",
        (115, 157, 220),
    ),
    ("07.02", "Kidney"): (
        "design",
        "Kidney samples lack a matched independent control group or two linked clinical groups.",
        (79, 229),
    ),
    ("07.04", "Bladder"): (
        "cell_calling",
        "The bladder study was excluded because its droplet matrix lacked a validated cell selection.",
        (),
    ),
    ("08.04", "Oral_mucosa"): (
        "no_project",
        "No oral lichen planus project in the current single-cell atlas.",
        (),
    ),
    ("08.09", "Pulp"): (
        "size",
        "One study has fewer than three donors in an arm. The other lacks two linked groups.",
        (37, 210),
    ),
}


@lru_cache(maxsize=1)
def _sites():
    # Cache only an index of public anatomy codes. Never cache a user's gene.
    sites = defaultdict(set)
    for row in clinical70.query()["coverage"]:
        if row["dx"]:
            sites[row["dx"]].add(row["site"])
    return {k: tuple(sorted(v)) for k, v in sites.items()}


def lookup(dx, site):
    """Exact coverage and optional links within one diagnosis.

    Counts cover models across all genes, cell types and study designs.
    No other site is selected on the user's behalf. Reject empty selectors
    so that an all-diseases count cannot appear as a disease-specific result.
    """
    if not isinstance(dx, str) or not isinstance(site, str) or not dx.strip() or not site.strip():
        raise ValueError("Choose both a disease and a tissue.")
    dx, site = dx.strip(), site.strip()
    selected = clinical70.query(dx, site)
    if selected["models"]:
        reason, message = "covered", ""
    else:
        fallback = ("no_site", "No donor model matches this disease and tissue.", ())
        reason, message, _ = NOTES.get((dx, site), fallback)
    alternatives = []
    for other in _sites().get(dx, ()):
        if other != site:
            data = clinical70.query(dx, other)
            if data["models"]:
                alternatives.append(
                    {k: data[k] for k in ("dx", "site", "projects", "contrasts", "models")}
                )
    return dict(reason=reason, message=message, alternatives=alternatives)
