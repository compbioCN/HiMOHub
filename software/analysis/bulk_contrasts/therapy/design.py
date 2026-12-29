from peek import *

doses = {}


def define(keys, drug, time):
    for k in keys.split():
        doses[k] = (drug, time)


for k in bulk:
    if int(k[1:]) < 30 and k.startswith("A"):
        drug, _, wk = data[k]["contrast"].split("__")[1].partition("_week")
        doses[k] = drug, "week " + (wk or ("12" if k in ["A12", "A13"] else "6"))
define("A105", "triple DMARD", "month 6")
define("A245", "periodontal therapy", "week 6 vs week -1")
define("A246", "periodontal therapy", "week 10 vs week -1")
define("A258", "ustekinumab", "week 8")
define("A259", "placebo", "week 8")
define("A824", "NB-UVB", "week 12")
define("A833", "placebo", "week 48")
define("A834", "tocilizumab", "week 48")
define("A852", "canakinumab", "day 3 vs day 1")
define("A853", "placebo", "day 3 vs day 1")
define("A878", "bronchial thermoplasty", "after 1st intervention")
define("A890", "abatacept", "week 16")
define("A891", "methotrexate", "month 3")
define("A893", "rituximab", "week 12")
define("A1001", "interferon beta", "month 3")
define("A1046", "chaperonin 10", "day 56")
define("A1049", "etanercept", "week 12")
define("A1050", "ustekinumab 90mg", "week 12")
define("A1051", "ustekinumab 45mg", "week 12")
define("A1073 A472", "secukinumab", "week 12")
define("A1074 A1110", "placebo", "week 12")
define("A1109", "tofacitinib", "week 12")
define("B26 B27", "infliximab", "week 2")
define("B30 B31", "placebo", "post; interval unverified")
define("B32 B33", "probiotics", "post; interval unverified")
define("B52", "nilotinib", "month 12")
define("B72", "nabiximols", "week 4")
define("B79", "propionate", "day 14")
define("B90", "dimethyl fumarate", "month 6")
for i, j in enumerate((4, 14, 42, 84), 91):
    define("B" + str(i), "secukinumab", "day " + str(j))
define("B97", "cerdulatinib", "day 14")
define("B99", "placebo", "week 2")
define("B101", "SB414 6%", "week 2")
define("B103", "SB414 2%", "week 2")
for i, j in enumerate((1, 2, 4), 122):
    define("B" + str(i), "ixekizumab", "week " + str(j))
define("B133", "bronchial thermoplasty", "post; interval unverified")
define("A476 A477 A478 A479 A480", "adalimumab or tofacitinib", "month 1")
define("A488", "placebo", "week 6")
define("A489", "tofacitinib", "week 6")
define("A1167", "methotrexate", "week 12")
assert set(doses) == set(bulk + sc)
placebo = dict(
    A16="A15",
    A258="A259",
    A834="A833",
    A852="A853",
    A1073="A1074",
    A1109="A1110",
    B32="B30",
    B33="B31",
    B101="B99",
    B103="B99",
    A489="A488",
)
lesions = {
    "PsO_skin": "A279 A1072 A300 B118 A1108",
    "RA_synovium": "A37 A77",
    "UC_colon": "A1 A4",
    "CD_colon": "A947 A268",
    "CD_ileum": "A257 A73 A1143",
    "AD_skin": "A302 B116 B117 A823",
    "SSc_skin": "A80 A939",
    "PD_gingiva": "A30 A32",
}
active = {
    "PsO_skin": "A18 A19 A20 A21 A26 A27 A28 A29 A1049 A1050 A1051 A1073 A1074 A1109 A1110 B122 B123 B124 A472",
    "RA_synovium": "A12 A13 A105 A890 A893",
    "UC_colon": "A15 A16 B30 B31 B32 B33",
    "CD_ileum": "A258 A259",
    "AD_skin": "B97 B99 B101 B103",
    "SSc_skin": "A833 A834 B52 A488 A489",
}
location = {k: site for m in [lesions, active] for site, ks in m.items() for k in ks.split()}
links = {s["project"]: s for s in tsv(p4 / "bulk/reuse_blocks.tsv")}
blocks = {k: links.get(r["project"], {}).get("block_id", r["project"]) for k, r in data.items()}
disco = {blocks["A" + r["id"]] for r in tsv(p4 / "integration/design.tsv")}
studies = {r["project"]: r for r in tsv(p1 / "tables/studies.tsv")}


def meta(k):
    r = data[k]
    site = location.get(k, "")
    drug, visit = doses.get(k, ("", ""))
    aux = links.get(r["project"], {})
    anchor = [h for h in lesions.get(site, "").split() if blocks[h] != blocks[k]]
    return dict(
        model=k,
        db="study_harmonization" if k[0] == "A" else "assay_comparisons",
        id=k[1:],
        contrast=r["contrast"],
        project=r["project"],
        block=blocks[k],
        disease_id=r["disease_id"],
        tissue=r["tissue"],
        modality=r["modality"],
        lineage=r.get("lineage") or "",
        drug=drug,
        visit=visit,
        n=r["n1"],
        n0=(r["n1"] if k in doses else r["n0"]),
        unit=("patient_pair" if k in doses else r["unit"]),
        role=("placebo" if drug == "placebo" else "active") if k in doses else "reference",
        scale=r["scale"],
        site=site,
        reference_models="|".join(anchor),
        candidate_source_overlap=int(blocks[k] in disco),
        shared_blocks_with=aux.get("linked_projects", ""),
        pair_basis="title"
        if k
        in [
            "A824",
            "B133",
            "A878",
            "A245",
            "A246",
            "B30",
            "B31",
            "B32",
            "B33",
            "B91",
            "B92",
            "B93",
            "B94",
        ]
        else "published_design",
        source_note=r.get("comparison", r["notes"]),
        url=studies.get(r["project"], {}).get("study_url", ""),
    )


if __name__ == "__main__":
    out("models.tsv", [meta(k) for k in bulk + sc + ref])
    layer_response = set("A747 A748 A957 B22 B55 B56 B57 B78 B438 B439 B446".split())
    other_therapy = set(
        "A435 A436 B200 B201 B214 B215 B359 B360 B380 B381 B433 B434 B435 B436 B469".split()
    )
    catalog = []
    for k, r in data.items():
        code = "not_confirmed_pre_post"
        if k in doses:
            code = "paired_RNA"
        elif k in ref:
            code = "reference_only"
        elif k in layer_response:
            code = "outcome_strata"
        elif k in other_therapy:
            code = "related_nonRNA"
        elif k in ["A10", "A11", "A14", "A17", "A718", "A719", "A739", "A740"]:
            code = "reused_or_interaction"
        elif k in ["B20", "B108", "B109", "B178", "B179"]:
            code = "ex_vivo"
        elif k in ["A483", "B13", "B18"]:
            code = "time_or_disease_state"
        catalog.append(
            dict(
                model=k,
                project=r["project"],
                contrast=r["contrast"],
                disease_id=r["disease_id"],
                tissue=r["tissue"],
                modality=r["modality"],
                unit=r["unit"],
                grouping=r.get("comparison", r["notes"]),
                tier=code,
                n1=r["n1"],
                n0=r["n0"],
            )
        )
    out("inventory.tsv", catalog)
    out("response_registry.tsv", [r for r in catalog if r["tier"] == "outcome_strata"])
    out("other_layers.tsv", [r for r in catalog if r["tier"] == "related_nonRNA"])
