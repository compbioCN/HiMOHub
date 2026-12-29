from base import *
import re

s = collections.defaultdict(list)
for r in rows("inventory/methyl_sample_fields.tsv.gz"):
    s[r["file_id"]].append(r)
design = []
om = []
simple = {
    "53849": ("08.01", "oral swab", "periodontitis", "Normal"),
    "173081": ("08.01", "gingiva", "Periodontitis", "Healthy"),
    "267170": ("08.01", "gingiva", "PD", "Healthy"),
    "46650": ("01.01", "synovial fibroblasts", "Rheumatoid arthritis", "Osteoarthritis"),
    "111942": ("01.01", "PBMC", "rheumatoid arthritis", "healthy control"),
    "42861": ("01.01", "PBL", "rheumatoid arthritis", "Normal"),
    "117929": ("01.05", "PBMC", "SSc", "NC"),
    "198972": ("01.02", "keratinocytes", "systemic lupus erythematosus", "healthy control"),
    "179801": ("01.02", "blood B cells", "systemic lupus erythematosus (SLE)", "control"),
    "166373": ("01.04", "labial salivary gland", "Sjogrens Syndrome", "symptomatic not Sjogrens"),
    "109446": ("03.01", "nasal epithelium", "asthma", "control"),
    "118468": ("03.02", "PBMC", "COPD", "normal"),
    "107143": ("05.01", "whole blood", "Atherosclerosis", "Healthy"),
    "152084": ("06.02", "PBMC", "Atopic dermatitis", "Control"),
    "137716": ("03.01", "airway epithelial cells", "Asthmatic", "Healthy"),
    "40360": ("04.01", "frontal white matter", "Multiple sclerosis", "Control"),
    "92511": ("03.02", "lung parenchyma", "COPD lung tissue", "Smoker lung tissue"),
    "119078": ("02.09", "saliva", "Coeliac", "Control"),
    "85566": ("03.01", "airway epithelial cells", "Asthma", "Control"),
    "241366": ("02.06", "liver", "MASH", "Healthy"),
    "106648": ("04.01", "peripheral blood", "MS case", "Healthy control"),
}
for p in rows("methyl/extract.tsv"):
    fid = p["file_id"]
    r = s[fid]
    k = p["project"][7:]
    gs = "GSE" + k
    assert len({t["sample_id"] for t in r}) == len(r)

    def add(dx, ti, c, z, pred=lambda x: True, suf="", paired=False):
        def label(x):
            return x["disease_raw"] or x["source_name"]

        use = [x for x in r if pred(x) and label(x) in (c, z)]
        if paired:
            pairs = collections.defaultdict(list)
            for u in use:
                i = re.search(r" (\d+)[AB]$", u["title"])
                if i:
                    pairs[i[1]].append(u)
            use = [
                u for a in pairs.values() if len(a) == 2 and set(map(label, a)) == {c, z} for u in a
            ]
        if min(sum(label(x) == g for x in use) for g in (c, z)) < (4 if paired else 3):
            om.append([k, ti, c, len(use)])
            return
        assert not any(t["sample_id"] == "" for t in use)
        scale = {
            "173081": "matrix_signal",
            "104471": "logit_signal",
            "85566": "normalized_signal",
        }.get(k, "beta")
        for x in use:
            val = lambda name: re.search(name + ': ([^"]+)', x["characteristics_json"])
            a = re.match("[0-9.]+", x["age_raw"])
            batch = (
                val("batch")
                if k == "173081"
                else val("smoking status")
                if k in ("106648", "42861")
                else None
            )
            design.append(
                dict(
                    contrast=gs + "_" + x["platform"] + suf,
                    project=gs,
                    file_id=fid,
                    disease_id=dx,
                    tissue=ti,
                    scale=scale,
                    sample=x["sample_id"],
                    arm=int(label(x) == c),
                    case_label=c,
                    ref_label=z,
                    sex=(val("Sex")[1] if k == "152084" else x["sex"]),
                    age=a[0] if a else "",
                    batch=batch[1] if batch else "",
                    chip=(
                        x["title"].split("_")[0]
                        if k == "106648"
                        else val("ChIP")[1]
                        if k == "85566"
                        else ""
                    ),
                    well=(
                        x["title"].split("_")[1]
                        if k == "106648"
                        else val("well")[1]
                        if k == "85566"
                        else ""
                    ),
                    pair=re.search(r" (\d+)[AB]$", x["title"])[1] if paired else "",
                )
            )

    if k in simple:
        add(*simple[k])
    if k == "173081":
        add("08.02", "gingiva", "Gingivitis", "Healthy", suf="_gingivitis")
    if k in ("32146", "42921", "32148"):
        for d, label in [
            ("02.01", "Crohn's disease"),
            ("02.02", ("U" if k == "42921" else "u") + "lcerative colitis"),
        ]:
            add(
                d,
                "peripheral blood" if k == "32148" else "colon mucosa",
                label,
                "normal",
                suf="_CD" if d == "02.01" else "_UC",
                paired=k == "32148",
            )
    if k == "52074":
        add(
            "03.01",
            "nasal epithelium mock",
            "Asthmatic",
            "Non-Asthmatic",
            lambda x: "Mock" in x["title"],
        )
    if k == "104471":
        for n in ["PBMC", "Nasal", "bronch"]:
            add("03.01", n, "Asthma", "Normal", lambda x: "_" + n in x["title"], suf="_" + n)
    if k in ["157651", "111396"]:
        for n in ["Parenchymal", "Airway"]:
            add(
                "03.01" if k == "157651" else "03.02",
                n + " fibroblasts",
                "Asthmatic" if k == "157651" else "COPD",
                "Healthy",
                lambda x: x["source_name"].startswith(n),
                suf="_" + n,
            )
    if k == "164468":
        for n in ["synovium", "PBMC"]:
            add(
                "01.01",
                n + " CD3 T",
                "RA " + n + " CD3+ T cells",
                "OA " + n + " CD3+ T cells",
                suf="_" + n,
            )
    if k == "121192":
        for i, n in enumerate(["Monocyte", "naive CD4+T-cells", "memory CD4+T-cells"]):
            add(
                "01.01",
                n,
                "Early Rheumatoid Arthritis",
                "Healty control",
                lambda x: x["source_name"] == n,
                suf="_cell" + str(i),
            )
    if k == "166207":
        add(
            "04.01",
            "anterior brain glia",
            "MS",
            "NNC",
            lambda x: "Anterior" in x["characteristics_json"],
        )
    if k == "217124":
        add(
            "02.01",
            "mesenteric adipose stem cells",
            "Active Crohn’s Disease",
            "Healthy",
            lambda x: "_hMES_" in x["title"],
        )
write("methyl/design.tsv", design)
print("omitted", om)
print("compared", len(set(x["contrast"] for x in design)), len(set(x["project"] for x in design)))
