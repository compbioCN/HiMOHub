# Keep platform-specific assays, sorted subsets and overlapping groups distinct.
for target in (
    "CD4+ T-cells",
    "CD19+ B-Cells",
    "CD14+ Monocytes",
    "CD45RO-RA+ Naive T-cells",
    "CD45RO+RA- Memory T-cells",
    "CD25+CD127- Regulatory T-cells",
):
    a = [r for r in lst(59250) if r["cell_type_raw"] == target]
    donors = defaultdict(list)
    for r in a:
        donors[r["title"].split(".")[0]].append(r)
    # one per donor and cell type, earliest available time/replicate
    dedup = [sorted(v, key=lambda z: z["title"])[0] for v in donors.values()]
    plates = defaultdict(set)
    for r in dedup:
        plates[meta(r)["sentrix.barcode"]].add(r["disease_raw"])
    chosen = {r["sample_id"] for r in dedup if len(plates[meta(r)["sentrix.barcode"]]) == 2}
    add(
        59250,
        "01.02",
        target,
        "Systemic Lupus Erythematosus",
        "control",
        lambda z, v: z["sample_id"] in chosen,
        batch=lambda z, v: v["sentrix.barcode"],
        tag=a[0]["title"].split(".")[-1],
    )
for drug in ("Ada", "Etn"):
    add(
        138653,
        "01.01",
        "pretreatment PBMC " + drug,
        "good",
        "no",
        lambda z, v: v["drug"] == drug,
        group=lambda z, v: v["response"],
        tag=drug,
    )
add(
    73894,
    "06.01",
    "skin",
    "Psoriasis",
    "Normal",
    lambda z, v: z["source_name"].startswith(("psoriatic skin", "normal skin")),
)
add(
    46394,
    "05.01",
    "aorta",
    "lesion",
    "normal aorta",
    lambda z, v: z["title"].startswith(("Atherosclerotic lesion", "Aortic tissue")),
    group=lambda z, v: "lesion" if "lesion" in z["title"] else "normal aorta",
    pair=lambda z, v: z["title"].split()[-1],
    tag="matched",
)
for dis, nm in [("02.01", "Crohn's disease"), ("02.02", "ulcerative colitis")]:
    add(
        32148,
        dis,
        "peripheral blood",
        nm,
        "normal",
        lambda z, v: v["twin"] == "NA",
        tag="CD" if dis == "02.01" else "UC",
    )
for n, tissue in ((61257, "adipose"), (61259, "skeletal muscle")):
    add(n, "02.06", tissue, "NASH", "HealthyObese", group=lambda z, v: v["diseasestatus"])
add(
    63315,
    "06.01",
    "epidermis",
    "PRE-UV",
    "CONTROL",
    group=lambda z, v: v["treatment"],
    tag="baseline",
)
add(
    63315,
    "06.01",
    "epidermis",
    "POST-UV",
    "PRE-UV",
    group=lambda z, v: v["treatment"],
    pair=lambda z, v: z["title"].split("_")[-1],
    tag="phototherapy",
)
add(
    75679,
    "01.04",
    "whole blood",
    "high fatigue",
    "low fatigue",
    group=lambda z, v: z["title"].split("_")[1] + " fatigue",
    tag="fatigue",
)
for code, nm in (("01.02", "SLE"), ("07.02", "SLE+LN")):
    add(
        82218,
        code,
        "PBMC",
        nm,
        "NC",
        group=lambda z, v: re.search(r"\[([A-Z+]+)\d+\]", z["title"])[1],
        tag=nm.replace("+", "_"),
    )
add(
    151017,
    "04.01",
    "BAL oxBS",
    "MS",
    "H",
    lambda z, v: z["title"].startswith("OX_"),
    batch=lambda z, v: v["smoking_status"],
    tag="oxBS",
)


# matched within CD only; no clinical labels inferred from suffix
def biopsies(z, v):
    if "subject id" in v:
        return (
            v["tissue subtype"]
            .replace("Crohns inflamed biopsy", "Inflamed")
            .replace("Crohns non-inflamed biopsy", "Non-inflamed")
        )
    return v["status"]


add(
    103027,
    "02.01",
    "colon biopsy",
    "Inflamed",
    "Non-inflamed",
    lambda z, v: v.get("tissue subtype", "").startswith("Crohns"),
    group=biopsies,
    pair=lambda z, v: re.search("sCD[0-9]+", z["title"])[0],
    tag="matched",
)
for lineage, label in [("CD14+ Monocytes", "CD14"), ("CD4+ Tcells", "CD4")]:
    for visit in ["3m", "6m"]:
        add(
            130491,
            "04.01",
            lineage + " DMF",
            visit,
            "BL",
            lambda z, v: v["cell type"] == lineage,
            group=lambda z, v: v["time"],
            pair=lambda z, v: v["individual"],
            tag=label + "_" + visit,
        )
add(149759, "05.01", "atherosclerotic plaque", "unstable lesion", "stable lesion")
add(247524, "09.01", "leukocytes", "Septic shock", "CIP", tag="shock")
add(247524, "09.01", "leukocytes", "Sepsis", "CIP", tag="sepsis")
add(
    151278,
    "06.01",
    "peripheral blood",
    "ER",
    "PR",
    group=lambda z, v: v["response"],
    batch=lambda z, v: v["biological drug"].lower(),
    tag="response",
)
add(
    161485,
    "03.01",
    "nasal epithelium",
    "severe",
    "nonsevere",
    group=lambda z, v: {"1": "severe", "0": "nonsevere"}.get(v.get("asthma severity (1=severe)")),
    batch=lambda z, v: v["cohort"],
    tag="severity",
)
add(
    104087,
    "03.01",
    "nasal epithelium",
    "LONG",
    "SHORT",
    lambda z, v: v["time"] == "T0",
    group=lambda z, v: v["length of stay"],
    tag="length_of_stay",
)
add(
    56553,
    "03.01",
    "PBMC",
    "yes",
    "no",
    lambda z, v: v["sample treatment"] == "FAP" and v["time (hr)"] == "0",
    group=lambda z, v: v["asthma diagnosis"],
    tag="baseline",
)
