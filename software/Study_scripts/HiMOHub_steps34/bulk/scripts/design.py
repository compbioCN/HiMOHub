from common import *

jobs = []
members = []
screen = []
sources = {gn(x["project"]): x for x in read("all_sources.tsv") + read("additional_sources.tsv")}
write("staged.tsv", list(sources.values()))
updates = json.loads((work / "new.json").read_text())
for g, w in updates.items():
    if "GEO/GSE" + g not in remain:
        bps["GEO/GSE" + g] = w
        remain["GEO/GSE" + g] = w
review = {int(x["id"]): x for x in read("matrix_review.tsv") + read("new_review.tsv")}
outside = set(
    x["sample_id"]
    for p in [
        p2 / "design/samples.tsv",
        p3 / "bulk/membership.tsv",
        p3b / "bulk/membership.tsv",
        pf / "bulk/membership.tsv",
    ]
    for x in read(p)
)


def match(x, k, y):
    return bool(re.search(y, x.get(k) or "", re.I))


def pick(alist, k, p):
    return [x for x in alist if match(x, k, p)]


def add(
    tag,
    tissue,
    one,
    zero,
    a="case",
    b="healthy",
    key="disease_raw",
    sel=lambda x: True,
    dx="",
    pair=None,
    note="",
    block="",
    role="tissue_check",
    unique=None,
):
    ct = f"GSE{g}__{tag}"
    if g not in review:
        return
    row = review[g]
    vals = [x for x in s if sel(x) and x["sample_id"] in keys]
    c = pick(vals, key, one)
    d = pick(vals, key, zero)

    def hold(reason):
        screen.append(dict(contrast=ct, n1=len(c), n0=len(d), reason=reason))

    if unique:
        c = list({unique(r): r for r in reversed(c)}.values())
        d = list({unique(r): r for r in reversed(d)}.values())
        note += " | first available GSM per donor"
    if pair:
        C = {pair(r): r for r in c}
        D = {pair(r): r for r in d}
        both = sorted(set(C) & set(D))
        if len(C) < len(c) or len(D) < len(d) or any(not str(i).strip() for i in both):
            return hold("ambiguous pairing key")
        c = [C[i] for i in both]
        d = [D[i] for i in both]
        role = "paired"
    use = c + d
    if min(len(c), len(d)) < 3:
        return hold("fewer than three usable samples per arm")
    if {r["platform"] for r in use}.__len__() != 1:
        return hold("mixed platforms")
    if len({keys[x["sample_id"]] for x in use}) != len(use):
        return hold("nonunique GSM or column")
    if any(r["organism"] != "Homo sapiens" for r in use):
        return hold("organism")
    if any(r["sample_id"] in outside for r in use):
        return hold("shared GSM with prior analysis")
    donors = [
        r["donor_id"]
        for r in use
        if r["donor_id"] and r["donor_id"].lower() not in ("na", "none", "unknown", "n/a")
    ]
    if g == 32591:
        if any(len({x["donor_id"] for x in z}) < len(z) for z in (c, d)):
            return hold("repeat within kidney arm")
        donors = []
        note += " | local donor codes recur across LN and living donor, analyzed at sample level"
    if not pair and len(donors) != len(set(donors)):
        return hold("repeated donor identifier")
    if g == 106358:
        return hold("equimolar cDNA pool reference needs channel verification")
    if g == 287879:
        return hold("near identical sample profiles r>0.999, unit unresolved")
    if g == 143754:
        return hold("tumor-adjacent comparator only")
    if g == 182797:
        return hold("previous pool warning not resolved")
    if g == 17755 or g == 20864:
        return hold("shared GSM across GSE17755 and GSE20864 plus substantial incomplete data")
    if g == 208303:
        note += " | removed duplicate Excel date labels 01-Mar and 02-Mar"
    if g == 237398:
        note += " | within apical periodontitis, balanced sex"
    if g in (179153, 58095):
        block = "SSc_skin_blood_58095"
    if g in (153007, 179731, 171244):
        note += " | pairing from source titles"
    if g in (17393, 147878, 57148):
        note += " | shared source block, do not add as independent"
    if g == 159751:
        return hold("treatment completely confounded by disease")
    platform = c[0]["platform"]
    array = row["array"] == "1"
    if g in [125916, 64598, 171896, 299639]:
        row["scale"] = {125916: "RPKM", 64598: "RPKM", 171896: "normalized_counts", 299639: "TPM"}[
            g
        ]
    if (
        row["scale"] not in ["RPKM", "normalized_counts", "FPKM", "TPM"]
        and not array
        and (float(row["min"]) < 0 or float(row["fraction"]) > 0)
    ):
        return hold("not integer counts")
    if not array and row["scale"] == "unknown" and g not in (300310, 208303):
        return hold("count status uncertain")
    centered = (
        float(row["min"]) < -0.2
        or g in [172188, 176440, 224842, 45867, 17755, 153007, 115857, 116626, 146560]
    ) and array
    if g in (26378, 26440, 8121, 9692):
        return hold("relative intensity or ratio, cross-study reuse under review")
    if centered:
        note += " | deposited normalized signal units, score omitted"
    signed_intensity = (
        g in (39340, 17048, 19224, 117928, 125818, 100152, 100153, 100159, 126307, 32707, 57183)
        and float(row["max"]) > 35
        and float(row["min"]) < 0
    )
    if signed_intensity:
        note += " | asinh intensity on log2 scale; no panel"
    if array and float(row["max"]) > 35 and float(row["min"]) < 0 and not signed_intensity:
        return hold("array with negative values and high maxima")
    if g == 179285:
        return hold("two-color test/reference array scale ambiguous")
    if g in (300310, 208303):
        note += " | GEO processing confirms featureCounts or HTSeq"
    if g == 102628:
        note += " | two headers, only invariant names at invariant positions used"
    if g in (93776, 93683, 94510):
        block = "RA_SS_sorted_cells_review"

    dID = dx or bps[p]["disease_ids"].split("|")[0]
    assert dID in bps[p]["disease_ids"].split("|")
    adj = ["pair"] if pair else []
    if not pair:
        if g == 237398:
            adj.append("sex")
        if min(len(c), len(d)) >= 8:
            ages = [x["age_raw"] or "" for x in use]
            if (
                all(re.fullmatch(r"[0-9]+([.][0-9]+)?", v) and 0 < float(v) < 115 for v in ages)
                and len(set(ages)) >= 4
            ):
                adj.append("age")
            if all({x["sex"] for x in a} == {"M", "F"} for a in (c, d)):
                adj.append("sex")
        if (
            g in (76894, 103174, 122612, 148004)
            and all("@batch" in x for x in use)
            and len({x["@batch"] for x in use}) > 1
        ):
            adj.append("batch")
    jobs.append(
        dict(
            contrast=ct,
            project=p,
            disease_id=dID,
            tissue=tissue,
            role=role,
            block_id=block or remain[p]["block_id"],
            group1=a,
            group0=b,
            n1=len(c),
            n0=len(d),
            unit="paired_person" if pair else ("donor" if len(donors) == len(use) else "sample"),
            platform=platform,
            assay="array"
            if array
            else (
                "normalized"
                if row["scale"] in ("RPKM", "normalized_counts", "FPKM", "TPM")
                else "counts"
            ),
            transform=(
                "asinh_log2"
                if signed_intensity
                else "source_units"
                if centered
                else ("log2(x+1)" if float(row["max"]) > 35 else "source_log")
            )
            if array
            else (
                "log2(" + row["scale"] + "+1)"
                if row["scale"] in ("RPKM", "normalized_counts", "FPKM", "TPM")
                else "voom_TMM"
            ),
            covariates="+".join(adj) or "none",
            notes=note.strip(" |"),
            file_id=sources[g]["file_id"],
        )
    )
    for i, x in enumerate(use):
        members.append(
            dict(
                contrast=ct,
                sample_id=x["sample_id"],
                arm="case" if i < len(c) else "control",
                col=keys[x["sample_id"]],
                age=x["age_raw"] if "age" in adj else "",
                sex=x["sex"] if "sex" in adj else "",
                batch=x["@batch"] if "batch" in adj else "",
                packyears="",
                pair="id" + str(i % len(c) + 1) if pair else "",
            )
        )


def dx(tissue, c, d, a, b="healthy", **kwargs):
    add("contrast", tissue, c, d, a, b, **kwargs)


def title(tissue, c, d, a, b="healthy", **kwargs):
    add("contrast", tissue, c, d, a, b, key="title", **kwargs)


def only(k, v):
    return lambda r: r.get(k) == v


def pat(k, v):
    return lambda r: match(r, k, v)


def idhead(r):
    return r["title"].split("_")[0]


for g in sorted(review):
    p = "GEO/GSE" + str(g)
    keys = json.loads((work / f"{g}.keys").read_text())
    s = updates[str(g)]["rows"] if str(g) in updates else samples(g)
    if review[g]["array"] == "1" and str(g) not in updates:
        numeric = {x["sample_id"] for x in links[p]}
        keys = {k: v for k, v in keys.items() if k in numeric}
    for r in s:
        for part in json.loads(r["characteristics_json"]):
            if ": " in part:
                k, v = part.split(": ", 1)
                r["@" + k] = v
    if g == 25724:
        dx("pancreatic islets", "^type 2", "^non-diabetic", "type 2 diabetes", "non-diabetic")
    if g == 76894:
        dx(
            "pancreatic islets",
            "^T2D$",
            "^ND$",
            "type 2 diabetes",
            "non-diabetic",
            note="IMIDIA organ donor cohort",
        )
    if g == 25401:
        title(
            "subcutaneous adipose",
            "^WAT_Obese",
            "^WAT_Nonobese",
            "obesity",
            "non-obese",
            note="women",
        )
    if g == 55200:
        for t in ["MHO", "MUO"]:
            add(
                t,
                "subcutaneous adipose",
                "^" + t,
                "^LH",
                "metabolically " + ("healthy" if t == "MHO" else "unhealthy") + " obesity",
                "lean healthy",
                key="title",
            )
    if g == 299006:
        for t in ["Periapical abscess", "Periapical granuloma", "Radicular cyst"]:
            add(
                t.split()[-1],
                "oral tissue",
                "^" + t,
                "^Healthy pulp",
                t,
                "healthy dental pulp",
                key="source_name",
                role="anatomic_comparator",
                note="Different sites: periapical lesion versus healthy pulp; shared controls; targeted AmpliSeq",
            )
    if g == 237398:
        dx(
            "periapical tissue",
            "^Symptomatic",
            "^Asymptomatic",
            "symptomatic apical periodontitis",
            "asymptomatic apical periodontitis",
            key="@pain status",
        )
    if g == 89843:
        for code, a, i in [
            ("CP", "Chronic Pancreatitis", "02.08"),
            ("MS", "Multiple Sclerosis", "04.01"),
        ]:
            add(
                code,
                "blood platelets",
                "^" + a + "$",
                "^Healthy Control$",
                a,
                "healthy control",
                dx=i,
                sel=pat("title", "^Blood_Platelets_Vumc-"),
                unique=lambda x: x["title"].split("-")[1] + "_" + x["title"].split("-")[2],
                note="non-cancer arms, Vumc; retain first GSM per local group and numeric title prefix, sample level only",
            )
    if g == 100927:
        for k in ("femoral", "carotid", "infra-popliteal"):
            add(
                k,
                k + " artery",
                "^Atherosclerotic " + k,
                "^Control " + k,
                "atherosclerotic",
                "control",
                key="source_name",
            )
    if g == 103106:
        dx(
            "whole blood",
            "4 wks",
            "baseline",
            "nabiximols 4 weeks",
            "baseline",
            key="source_name",
            pair=lambda x: x["title"].split()[0],
        )
    if g == 103174:
        dx(
            "lung",
            "^CS$",
            "^S$",
            "current smokers with COPD",
            "current smokers without COPD",
            sel=only("@smoking", "yes"),
        )
    if g == 10325:
        for k in ["CD4", "CD19", "myeloid"]:
            add(
                k,
                "blood " + k + " cells",
                "^SLE " + k,
                "^healthy " + k,
                "SLE",
                "healthy",
                key="title",
            )
    if g == 10474:
        dx(
            "whole blood",
            "Acute Lung",
            "sepsis only",
            "sepsis and acute lung injury",
            "sepsis alone",
            key="source_name",
        )
    if g == 108000:
        for k in ["Chronic active", "Inactive"]:
            add(
                k.split()[0],
                "white matter",
                "^RIM_" + k,
                "^Control",
                k + " MS lesion rim",
                "control white matter",
                key="title",
            )
    if g == 111761:
        dx(
            "intestine",
            "anti-TNF responder",
            "anti-TNF non-responder",
            "anti-TNF responder",
            "non-responder",
            key="source_name",
        )
    if g == 116835:
        dx(
            "whole blood",
            "^14",
            "^baseline",
            "propionate 14 days",
            "baseline",
            key="@time point",
            pair=lambda x: x["@sample_pair"],
        )
    if g == 11691:
        title(
            "endometrium",
            "^Endometriosis-",
            "^Endometrium-",
            "ectopic",
            "eutopic",
            pair=lambda x: x["title"].split("-")[-1],
        )
    if g == 117928:
        dx("PBMC", "^SSc$", "^NC$", "systemic sclerosis", "normal")
    if g == 118243:
        dx(
            "nasal brushing",
            "^allergic",
            "^healthy",
            "allergic rhinitis baseline",
            "healthy",
            sel=lambda x: x.get("@timepoint", "").startswith("baseline")
            or x["disease_raw"] == "healthy",
        )
    if g == 120103:
        for k in ("fertile", "infertile"):
            add(
                k,
                "endometrium",
                "^Endometrium.*of " + k,
                "^Disease free.*of " + k,
                "ovarian endometriosis, " + k,
                "disease free, " + k,
            )
    if g == 12374:
        dx(
            "peripheral blood cells",
            "SLE patient",
            "healthy individual",
            "SLE",
            "healthy",
            key="source_name",
        )
    if g == 130478:
        dx(
            "blood CD4 T cells",
            "^6m$",
            "^BL$",
            "dimethyl fumarate 6 months",
            "baseline",
            key="source_name",
            pair=lambda x: x["title"].rsplit("_", 1)[0],
        )
    if g == 135511:
        for k in ("MS Lesion", "Normal Appearing"):
            add(
                k.split()[0],
                "motor cortex",
                "^" + k,
                "^n.a",
                "MS " + k,
                "healthy control",
                key="@normal appearing or ms lesion",
            )
    if g == 137220:
        for k in [4, 14, 42, 84]:
            add(
                "day" + str(k),
                "blood",
                "^" + str(k) + "$",
                "^0$",
                "secukinumab day " + str(k),
                "day 0",
                key="@day",
                pair=lambda x: x["title"].split(" day")[0],
            )
    if g == 168442:
        dx("urine cells", "^Sepsis", "^Systemic", "sepsis", "SIRS")
    if g == 17048:
        for k in ("RRMS", "PPMS", "SPMS"):
            add(k, "whole blood", ", " + k + "$", ", HC$", k, "healthy", key="source_name")
    if g == 178228:
        for k in [1, 2, 4]:
            add(
                "week" + str(k),
                "skin",
                "^week " + str(k) + "_",
                "^baseline_",
                "ixekizumab week " + str(k),
                "baseline",
                key="title",
                pair=lambda x: x["title"].split("_")[-1],
            )
    if g == 182600:
        dx(
            "PBMC",
            "^Acute myocarditis",
            "^Acute myocardial infarction",
            "acute myocarditis",
            "acute myocardial infarction",
            sel=only("@time", "0hr"),
        )
    if g == 19224:
        dx(
            "PBMC",
            "^relapse",
            "^stable",
            "MS relapse",
            "stable MS",
            key="@clinical state",
            pair=lambda x: x["title"].rsplit(" ", 1)[0],
        )
    if g == 194282:
        dx(
            "sinonasal tissue",
            "^Nasal polyp",
            "^Uncinate",
            "CRSwNP polyp",
            "normal uncinate tissue",
            key="source_name",
            note="site differs by arm",
            role="anatomic_comparator",
        )
    if g == 19903:
        dx(
            "induced sputum",
            "deficits",
            "normal FEV",
            "asthma, FEV1/FVC deficit",
            "asthma, normal FEV1/FVC",
        )
    if g == 205645:
        dx("kidney", "^NASH$", "^normal$", "NASH", "normal")
    if g == 223328:
        for k in ["positive", "negative"]:
            add(
                k,
                "gingiva",
                "Periodontitis",
                "Healthy",
                "periodontitis, EBV " + k,
                "healthy, EBV " + k,
                key="tissue_raw",
                sel=only("@ebv status", "EBV-" + k),
            )
    if g == 28315:
        dx("skin keratinocytes", "^allergic", "^healthy", "allergic asthma")
    if g == 30326:
        title(
            "nasal lavage",
            "x$",
            "c$",
            "acute exacerbation",
            "7-14 days after exacerbation",
            pair=lambda x: x["title"][:-1],
        )
    if g == 31014:
        title("peripheral leukocytes", "^GBS-", "^NC-", "GBS")
    if g == 33377:
        dx(
            "white blood cells",
            "^anti-TNF responder",
            "^anti-TNF non",
            "anti-TNF responder",
            "non-responder",
            key="@response",
        )
    if g == 35487:
        dx(
            "renal tubulointerstitium",
            "human IgAN",
            "living donor",
            "IgA nephropathy",
            "living donor",
            key="source_name",
        )
    if g == 39340:
        for k, i in [("RA", "01.01"), ("AS", "01.03")]:
            add(k, "synovial membrane", "^" + k, "^OA", k, "osteoarthritis", key="title", dx=i)
    if g == 42296:
        for k, i in [("RA", "01.01"), ("IBD", "02.01")]:
            add(
                k,
                "PBMC",
                "^week 2$",
                "^week 0$",
                k + " infliximab week 2",
                "baseline",
                key="@time",
                dx=i,
                sel=pat("disease_raw", "Rheumatoid" if k == "RA" else "Crohn"),
                pair=lambda x: x["@subject"],
            )
    if g == 45111:
        title(
            "induced sputum",
            "^Eosinophilic",
            "^Paucigranulocytic",
            "eosinophilic asthma",
            "paucigranulocytic asthma",
        )
    if g == 50395:
        dx("monocytes", "^Systemic", "^Healthy", "SLE")
    if g == 50594:
        for k in ["placebo", "probiotics"]:
            for l, pattern in [("active", "active UC"), ("remission", "in remission")]:
                add(
                    k + l,
                    "colonic mucosa",
                    pattern + ".*after " + k,
                    pattern + ".*before " + k,
                    l + " UC after " + k,
                    l + " UC before " + k,
                    key="source_name",
                    pair=lambda x: x["title"].removesuffix("_2")
                    if x["title"].count("_") >= 2 and "after" in x["source_name"]
                    else x["title"],
                )
    if g == 52471:
        dx("skin", "^Psoriasis", "^Normal", "psoriasis", "normal")
    if g == 55447:
        for k in ("CD4", "CD8", "CD14", "CD20"):
            for l in ("AA", "EA"):
                add(
                    l + "_" + k,
                    "blood " + k + " cells",
                    "^" + l + "_SLE_" + k,
                    "^" + l + "_Control_" + k,
                    "SLE " + l,
                    "control " + l,
                    key="source_name",
                )
    if g == 58178:
        dx(
            "endometrial tissue",
            "^Human Endometriotic",
            "^Normal",
            "endometriosis",
            "normal",
            key="source_name",
        )
    if g == 6012:
        title("skin", "^atopic", "^healthy", "atopic eczema")
    if g == 65239:
        title("blood eosinophils", "^Severe Asthma", "^Healthy Control", "severe asthma")
    if g == 6731:
        for k, i in [("CD", "02.01"), ("UC", "02.02")]:
            add(
                k,
                "colon",
                "^" + k + "-.*-Aff",
                "^N[0-9]",
                k + " affected",
                "normal",
                key="title",
                dx=i,
            )
    if g == 73953:
        dx("PBMC", "^IgA nephropathy", "^membranous", "IgA nephropathy", "membranous nephropathy")
    if g == 76808:
        dx("lung", "^SSc-ILD", "^Normal", "SSc-ILD", "normal")
    if g == 78068:
        for k in ("infliximab", "tocilizumab", "abatacept"):
            add(
                k,
                "whole blood",
                k + " administration, Remission",
                k + " administration, Non-remission",
                "subsequent remission on " + k,
                "non-remission",
                key="source_name",
                note="baseline expression; outcome-stratified",
            )
    if g == 83452:
        dx(
            "liver",
            "^NASH liver baseline",
            "^no NASH liver baseline",
            "NASH baseline",
            "no NASH baseline",
            key="source_name",
        )
    if g == 8361:
        dx(
            "peripheral blood cells",
            "patient with systemic onset",
            "healthy child",
            "systemic JIA",
            "healthy child",
            key="source_name",
        )
    if g == 100624:
        dx(
            "blood CD8 T cells",
            "resistant",
            "sensitive",
            "steroid-resistant asthma",
            "steroid-sensitive asthma",
            sel=pat("title", "day0$"),
        )
    if g == 120521:
        dx(
            "atherosclerotic plaque",
            "^unstable",
            "^stable",
            "unstable region",
            "stable region",
            key="@stability of region",
            pair=lambda x: x["@patient"],
        )
    if g == 120567:
        dx(
            "left ventricular wall",
            "^myocarditis",
            "^Dilated",
            "myocarditis",
            "dilated cardiomyopathy",
            key="@cardiac disease",
        )
    if g == 122612:
        for r in s:
            r["@batch"] = r["@sequencing batch"]
        dx(
            "CD4 T cells",
            "^flare$",
            "^no flare$",
            "RA flare",
            "no flare",
            key="@flare event",
            note="event strata; follow-up durations may vary",
        )
    if g == 125916:
        dx("CD56dim NK cells", "^atopic", "^control", "atopic dermatitis", "control")
    if g == 141570:
        dx(
            "lesional skin",
            "^D14",
            "^BL",
            "cerdulatinib D14",
            "baseline",
            key="@timepoint",
            pair=lambda x: x["@ptid"],
        )
    if g == 141571:
        for tag, label in [("P", "Placebo"), ("D6", "SB414 6%"), ("D2", "SB414 2%")]:
            add(
                tag + "_BL",
                "skin",
                "^Les$",
                "^Non-Les$",
                "AD lesion",
                "nonlesional",
                key="@tissue disease state",
                sel=lambda x: x["@treatment"] == label and x["@timepoint"] == "Baseline",
                pair=lambda x: x["@ptid"],
                note="baseline " + label,
            )
            add(
                tag + "_W2",
                "lesional skin",
                "^Week2$",
                "^Baseline$",
                label + " week 2",
                "baseline",
                key="@timepoint",
                sel=lambda x: x["@treatment"] == label and x["@tissue disease state"] == "Les",
                pair=lambda x: x["@ptid"],
            )
    if g == 143443:
        for k in ["Hip", "Knee"]:
            add(
                k,
                "RA " + k.lower() + " synoviocytes",
                "IL6",
                "Med",
                "IL-6",
                "medium",
                key="title",
                sel=only("@site", k),
                pair=lambda x: re.match("[0-9]+", x["title"])[0],
                note="ex vivo",
            )
    if g == 154200:
        for k, c, i in [("AD", "Atopic eczema", "06.02"), ("PS", "psoriasis", "06.01")]:
            add(
                k,
                "skin",
                "^lesional",
                "^non-lesional",
                c + " lesional",
                c + " nonlesional",
                key="tissue_raw",
                dx=i,
                sel=only("@diagnosis", c),
                pair=lambda x: x["@patient id"],
            )
    if g == 154988:
        dx(
            "RA B cells",
            "PD1 positive",
            "PD1 negative",
            "PD1 positive",
            "PD1 negative",
            key="@cell population",
            pair=lambda x: x["title"].split("-")[0],
        )
    if g == 158952:
        for k in ("ileum", "rectum"):
            add(
                k,
                k,
                "^Crohn",
                "^ulcerative",
                "Crohn disease",
                "ulcerative colitis",
                key="@disease state (diagnosis)",
                dx="02.01",
                sel=only("@tissue", k),
                unique=idhead,
            )
    if g == 171896:
        dx("salivary gland", "^ILD", "^non-ILD", "pSS with ILD", "pSS without ILD")
    if g == 182424:
        dx(
            "undifferentiated colonoids",
            "^Crohn",
            "^healthy",
            "Crohn disease",
            "healthy",
            key="@individual",
            note="organoid model",
        )
    if g == 192786:
        dx("intestinal biopsy", "^fibrotic", "^notfibrotic", "fibrotic CD", "nonfibrotic CD")
    if g == 199046:
        for k in range(1, 6):
            add(
                "v" + str(k),
                "skin",
                "^LS$",
                "^NL$",
                "AD lesional",
                "nonlesional",
                key="@tissue_source",
                sel=only("@visit", str(k)),
                pair=lambda x: x["@subject_id"],
                note="visit " + str(k),
            )
    if g == 206680:
        dx(
            "airway epithelial cells",
            "^Asthma$",
            "^Healthy",
            "asthma",
            "healthy",
            key="@aec donor_phenotype",
            sel=lambda x: "cultured alone" in x["source_name"]
            and "Vehicle" in x["@treatment exposure"],
            note="AECs alone, vehicle",
        )
    if g == 208587:
        dx(
            "whole blood",
            "^Severe COVID",
            "^Mild COVID",
            "severe COVID-19 sepsis",
            "mild COVID-19",
            key="@classification",
        )
    if g == 223799:
        for k in ["Macro", "Micro"]:
            add(
                k,
                "lesional skin",
                "^Psoriasis",
                "^Atopic",
                "psoriasis",
                "atopic eczema",
                dx="06.01",
                sel=only("@biopsy type", k + " biopsy"),
                note=k + " biopsy; potentially same participants across techniques",
            )
    if g == 224044:
        dx("gingiva", "^Peri", "^WT", "peri-implantitis", "healthy", key="@genotype")
    if g == 225731:
        for k in ["acpa", "rf"]:
            add(
                k,
                "synovium",
                "^1$",
                "^0$",
                "RA " + k + "=1",
                "RA " + k + "=0",
                key="@" + k,
                note="source indicator, not a disease versus healthy contrast",
            )
    if g == 228066:
        for k in ["esr", "crp"]:
            add(
                k,
                "PBMC",
                "^[+]$",
                "^-$",
                "SLE " + k + " positive",
                "SLE " + k + " negative",
                key="@" + k,
            )
    if g == 232753:
        dx("blood", "^sepsis", "^none", "sepsis day 0", "control")
    if g == 233900:
        dx("terminal ileum", "^CD$", "^Control", "Crohn disease", "control", key="@diagosis")
    if g == 237861:
        for k in ["hippocampus", "heart", "lung", "kidney", "colon"]:
            add(
                k,
                k,
                "^sepsis",
                "^control",
                "sepsis",
                "control",
                key="title",
                sel=only("@tissue", k),
            )
    if g == 239422:
        dx("liver", "^yes", "^no", "NASH in obesity", "obesity without NASH", key="@nash")
    if g == 299639:
        title("peripheral blood", "^AS_", "^HC_", "ankylosing spondylitis")
    if g == 55320:
        for k in ("CCR4NEG", "CCR4POS", "Naive"):
            add(
                k,
                "PBMC " + k + " T cells",
                "^asthmatic",
                "^healthy",
                "asthma",
                "non-asthmatic",
                sel=pat("title", "-" + k + "-"),
            )
    if g == 64598:
        dx(
            "alveolar macrophages",
            "^COPD smoker",
            "^smoker$",
            "COPD smoker",
            "smoker",
            key="@smoking status",
        )
    if g == 94897:
        dx(
            "synovial fluid B cells",
            "FcRL4pos",
            "FcRL4neg",
            "RA FcRL4+",
            "RA FcRL4-",
            key="title",
            pair=lambda x: x["@individual id"],
        )
    if g == 95078:
        title(
            "dermal fibroblasts", "^P_US", "^C_US", "Behcet disease", "control", note="media only"
        )
    if g == 96783:
        dx(
            "PBMC",
            "^Asthma$",
            "^Control$",
            "asthma",
            "control",
            key="@group",
            sel=only("@stim", "NS"),
        )
    if g == 125818:
        dx("PBMC", "^IgAN", "^healthy", "IgA nephropathy")
    if g == 126307:
        dx("PBMC", "^SLE", "^Control", "SLE", "control")
    if g in (141623, 141631):
        for k, i in [("asthma", "03.01"), ("rhinitis", "03.05")]:
            add(
                k,
                "whole blood",
                "^1$",
                "^0$",
                k + "=1",
                k + "=0",
                key="@" + k,
                dx=i,
                note="author binary phenotype; comorbid conditions allowed",
            )
    if g == 150707:
        for k in ["CD68", "CD8"]:
            add(
                k,
                "blood " + k,
                "^sepsis",
                "^Hemophagocytic",
                "sepsis",
                "HLH",
                sel=only("tissue_raw", k),
            )
    if g == 150797:
        title(
            "skin",
            "_skin_lesional_untreated$",
            "_skin_non-lesional_untreated$",
            "AD lesion",
            "AD nonlesional",
            pair=lambda x: x["title"].split("-")[0],
            sel=pat("title", "-[12]_"),
        )
    if g == 180394:
        dx("renal tubules", "^IgAN", "^Living donor", "IgAN", "living donor")
    if g == 216617:
        title(
            "bronchial epithelium",
            "post BT",
            "before BT",
            "post bronchial thermoplasty",
            "baseline",
            pair=lambda x: x["title"].split("_")[1],
        )
    if g == 57225:
        dx("skin", "^psoriasis$", "^eczema", "psoriasis", "eczema", pair=idhead)
    if g == 65204:
        dx("nasal epithelium", "^TRUE", "^FALSE", "asthma", "non-asthma", key="@asthma")
    if g == 78244:
        dx(
            "CD4 T cells",
            "^Multiple",
            "^healthy",
            "MS",
            "healthy",
            sel=pat("title", "unstimulated"),
        )

    if g in (100152, 100153, 100159):
        u = {
            100152: ("-JDM$", "juvenile dermatomyositis"),
            100153: ("-COPD$", "COPD"),
            100159: ("-(melioidosis|other infection)$", "sepsis"),
        }[g]
        dx(
            "whole blood",
            u[0],
            "-Control$",
            u[1],
            "control",
            key="source_name",
            note="GSE100150 subseries",
        )
    if g == 101353:
        dx(
            "large airway epithelium",
            "^COPD smoker",
            "^smoker$",
            "COPD smoker",
            "smoker",
            key="@smoking status",
            sel=only("source_name", "large airway epithelium cells"),
        )
    if g == 104066:
        dx(
            "renal glomeruli",
            "IgAN$",
            "^Healthy",
            "IgA nephropathy",
            "living donor",
            sel=pat("title", "^B1_"),
            note="NEPTUNE, B1 only",
        )
    if g == 109843:
        title(
            "blood CD4 T cells",
            "-PD1POS$",
            "-Tfh$",
            "SLE PD1POS",
            "SLE Tfh",
            pair=lambda x: x["title"].split("-")[0],
        )
    if g == 140161:
        for k in ["antissa", "antissb"]:
            add(
                k,
                "whole blood",
                "^Positive",
                "^Negative",
                "Sjogren " + k + " positive",
                "Sjogren " + k + " negative",
                key="@" + k + " status",
            )
    if g == 144521:
        for k in ["serum", "urine"]:
            add(
                k,
                k + " extracellular vesicles",
                "^Ulcerative",
                "^Healthy",
                "UC",
                "healthy",
                sel=pat("source_name", "^" + k + " Evs"),
            )
    if g == 148004:
        for r in s:
            r["@batch"] = r["@fixation/preservation technique"]
        for k, i, label in [("AE", "03.01", "asthma"), ("CN", "03.02", "COPD")]:
            add(
                k,
                "sputum",
                "^" + k + "$",
                "^HC$",
                label,
                "healthy",
                dx=i,
                note="batch denotes preservation",
            )
    if g == 57183:
        dx("whole blood", "^Systemic juvenile", "^Healthy", "systemic JIA", "healthy")
    if g == 65405:
        title(
            "lesional skin",
            "12mo$",
            "base$",
            "diffuse SSc month 12",
            "baseline",
            pair=lambda x: x["title"].split("_")[1].removesuffix("base"),
        )
    if g == 27543:
        for k in ["Sedentary", "Trained"]:
            add(
                k,
                "vastus lateralis",
                "^" + k + " COPD",
                "^" + k + " healthy",
                k + " COPD",
                k + " healthy",
                key="source_name",
            )
    if g == 27676:
        dx(
            "PBMC",
            "macroscopic",
            "microscopic",
            "IgAN macroscopic hematuria",
            "IgAN microscopic hematuria",
            key="source_name",
        )
    if g == 292448:
        dx(
            "plasma extracellular vesicles",
            "meningococcal septic shock",
            "healthy",
            "meningococcal septic shock",
            "healthy",
        )
    if g == 31685:
        title(
            "RA synovial fibroblasts",
            "resveratrol treated$",
            "pre-stimulated$",
            "resveratrol after IL-1",
            "IL-1 alone",
            pair=lambda x: x["source_name"],
            note="ex vivo",
        )
    if g == 32645:
        dx("cortex", "^multiple sclerosis", "^none", "MS cortical lesion", "control cortex")
    if g == 32707:
        dx(
            "whole blood",
            "^Sepsis Day 0",
            "^SIRS Day 0",
            "sepsis day 0",
            "SIRS day 0",
            key="source_name",
        )
    if g == 236055:
        for k in ("Rectum", "Ascending", "Descending", "Transverse", "Sigmoid"):
            add(
                k,
                k,
                "^Chronic_active$",
                "^None$",
                "UC chronic active",
                "UC without histologic inflammation",
                key="@inflammation_status",
                sel=only("@tissue", k),
            )
write("design.tsv", jobs)
write(work / "samples.tsv", members)
if screen:
    write("design_holds.tsv", screen)
print("planned", len(jobs), len(set(x["project"] for x in jobs)), len(members))
