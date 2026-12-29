from common import *

jobs = []
members = []
screen = []
sources = {gn(x["project"]): x for x in read("staged.tsv")}
review = {int(x["id"]): x for x in read("matrix_review.tsv")}
outside = set(
    x["sample_id"]
    for p in [p2 / "design/samples.tsv", p3 / "bulk/membership.tsv", p3b / "bulk/membership.tsv"]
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
    if g in (231691, 231692):
        block = "SSc_231691_231692"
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
    if not array and (float(row["min"]) < 0 or float(row["fraction"]) > 0):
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
    if array and float(row["max"]) > 35 and float(row["min"]) < 0:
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
        if min(len(c), len(d)) >= 8:
            ages = [x["age_raw"] or "" for x in use]
            if (
                all(re.fullmatch(r"[0-9]+([.][0-9]+)?", v) and 0 < float(v) < 115 for v in ages)
                and len(set(ages)) >= 4
            ):
                adj.append("age")
            if all({x["sex"] for x in a} == {"M", "F"} for a in (c, d)):
                adj.append("sex")
        if g in (143153, 40611, 179285) and all("@batch" in x for x in use):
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
            assay="array" if array else "counts",
            transform=(
                "source_units"
                if centered
                else ("log2(x+1)" if float(row["max"]) > 35 else "source_log")
            )
            if array
            else "voom_TMM",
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


allsets = " ".join(
    Path("scripts/" + x + ".txt").read_text()
    for x in ["priority", "extra", "wide", "tail"]
    if Path("scripts/" + x + ".txt").exists()
)
for g in map(int, allsets.split()):
    if g not in review:
        continue
    p = "GEO/GSE" + str(g)
    keys = json.loads((work / f"{g}.keys").read_text())
    s = samples(g)
    if review[g]["array"] == "1":
        numeric = {x["sample_id"] for x in links[p]}
        keys = {k: v for k, v in keys.items() if k in numeric}
    for r in s:
        for part in json.loads(r["characteristics_json"]):
            if ": " in part:
                k, v = part.split(": ", 1)
                r["@" + k] = v
    if g == 61490:
        dx("peripheral blood monocytes", "^Chronic", "^Health", "chronic periodontitis")
    if g == 77459:
        dx(
            "dental pulp",
            "^inflammed",
            "^normal",
            "irreversible pulpitis",
            "normal pulp",
            key="source_name",
        )
    if g == 112656:
        title(
            "synovial fibroblasts",
            "^RA_",
            "^OA_",
            "RA",
            "OA",
            note="RNA suffix removed for exact label match",
        )
    if g == 217012:
        title("synovial fibroblasts", "^RA_FLS", "^OA_FLS", "RA", "OA", sel=pat("title", "_UT$"))
    if g == 151897:
        title("blood CD1c+ cells", "^IAC[0-9]", "^HCC", "RA")
    if g == 175839:
        dx("PBMC", "SLE", "health", "Tibetan SLE", "Tibetan control")
    if g == 164885:
        title("PBMC", "^PSS", "^HC", "pSS")
    if g == 194234:
        dx("neutrophils", "primary", "healthy", "pSS")
    if g == 205812:
        dx("serum", "Anky", "normal", "AS")
    if g == 212613:
        dx("bone marrow MSC", "ankylosing", "healthy", "AS", note="adipogenic differentiation")
    if g == 165254:
        dx("PBMC", "Behcet", "Healthy", "Behcet")
    if g == 106230:
        dx("whole blood", "eosinophilic asthma", "healthy", "eosinophilic asthma")
    if g == 38003:
        dx(
            "airway smooth muscle",
            "^Atopic asthma",
            "^Atopic healthy",
            "atopic asthma",
            "atopic control",
        )
    if g == 58434:
        dx(
            "airway smooth muscle",
            "^Asthma",
            "^Control",
            "asthma",
            "control",
            sel=only("@treatment", "Baseline"),
        )
    if g == 94335:
        dx(
            "airway smooth muscle",
            "^asthma",
            "^non_",
            "asthma",
            "non-asthma",
            sel=only("@treatment", "vehicle"),
        )
    if g == 72713:
        dx(
            "sinonasal tissue",
            "chronic rhino",
            "^Normal",
            "nasal polyp",
            "sphenoid sinus mucosa",
            note="site and disease confounded",
        )
    if g == 107871:
        for k, t in [("Skin", "skin"), ("KC", "cultured keratinocytes")]:
            add(
                k,
                t,
                "^" + k + " PP",
                "^" + k + " NN",
                "psoriasis lesion",
                "normal",
                key="title",
                note="same study participants across tissues",
            )
    if g == 108743:
        dx("skin-derived MSC", "psoriasis", "normal", "psoriasis", "normal")
    if g == 139341:
        for k in ("Treg", "Teff"):
            add(k, "skin " + k, "^PSO" + k, "^Normal" + k, "psoriasis", key="title")
    if g in (115099, 122592):
        dx("skin", "acne inversa", "healthy", "hidradenitis")
    if g == 153224:
        title("gastric mucosa", "^CAG", "^CNAG", "atrophic", "nonatrophic")
    if g == 143323:
        dx("muscle", "dermato", "normal", "dermatomyositis", "normal")
    if g == 80183:
        dx("blood", "systemic", "control", "SLE", "control")
    if g == 157840:
        title("blood monocytes", "^(dc|lc)SSc", "^HC", "systemic sclerosis")
    if g == 157047:
        for k in ("Cd141", "Cd1c", "Mo"):
            add(
                k,
                "blood " + k,
                "^Rheum",
                "^control",
                "RA",
                "control",
                sel=pat("title", "^Blood_" + k + "_"),
            )
    if g == 157194:
        add(
            "baseline",
            "skin",
            "_AL_m0$",
            "_AN_m0$",
            "lesion",
            "nonlesion",
            key="title",
            pair=lambda r: r["@patient id"],
        )
    if g == 179731:
        title(
            "perilesional skin",
            "^AP",
            "^BP",
            "after NBUVB",
            "before NBUVB",
            pair=lambda x: re.search(r"\d+", x["title"])[0],
            note="paired by lesion title number",
        )
    if g == 206510:
        dx(
            "bronchial epithelial cells",
            "^asthma",
            "^control",
            "asthma",
            "control",
            sel=pat("title", "unstimulated"),
        )
    if g == 61141:
        dx(
            "tracheobronchial epithelial cells",
            "^asthmatic",
            "^non",
            "asthma",
            "non-asthma",
            sel=pat("title", "Veh$"),
        )
    if g == 174325:
        dx("PBMC", "asthma", "healthy", "asthma")
    if g == 159751:
        dx(
            "intestinal epithelium",
            "^CD",
            "^Non-IBD",
            "CD",
            "non-IBD",
            sel=only("@treatment", "Vehicle"),
        )
    if g == 300310:
        title("PBMC", "^RA", "^HC", "early RA")
    if g == 175759:
        dx(
            "kidney tubulointerstitium",
            "^IgAN",
            "^Control",
            "IgAN",
            "control",
            dx="07.01",
            sel=only("@technical outlier", "No"),
        )
    if g == 102628:
        title("skin", "^AD_WT", "^CO_WT", "AD WT", "control WT", sel=only("platform", "GPL20148"))
    if g == 159574:
        dx("salivary gland", "^pSS", "^non-pSS", "pSS", "non-pSS")
    if g == 231692:
        add(
            "baseline",
            "skin",
            "^systemic",
            "^normal",
            "systemic sclerosis",
            "normal",
            sel=lambda r: r["@timepoint"] != "Week 48",
        )
        for k in ("placebo", "tocilizumab"):
            add(
                k,
                "skin",
                "Week 48",
                "Baseline",
                k + " 48 weeks",
                "baseline",
                key="@timepoint",
                sel=only("@treatment", k),
                pair=lambda r: r["@subject id"],
            )
    if g == 231693:
        dx("lung", "^systemic", "^normal", "systemic sclerosis", "normal")
    if g == 194331:
        dx("whole blood", " AP$", "^Healthy", "acute pancreatitis", key="@pathology")
    if g == 146190:
        dx("duodenal biopsy", "celiac", "healthy", "celiac")
    if g == 126299:
        dx("intestinal epithelium", "Crohn", "healthy", "active CD", sel=pat("title", "B$"))
    if g == 75011:
        for k, t, i in [("AS", "asthma", "03.01"), ("AR", "rhinitis", "03.05")]:
            add(
                k,
                "blood memory T cells",
                "_" + k + "$",
                "_HC$",
                t,
                "non-allergic control",
                key="title",
                dx=i,
            )
    if g == 171244:
        title(
            "ileum",
            "^IMCD",
            "^NMCD",
            "inflamed",
            "noninflamed",
            pair=lambda r: r["title"][1:],
            note="paired by title CRP stratum and case number",
        )
    if g == 208303:
        dx(
            "intestinal mucosa",
            "^inflamed",
            "^non-inflamed",
            "inflamed",
            "noninflamed",
            key="source_name",
            pair=lambda r: r["@individual id"],
        )
    if g == 183973:
        for k in ("CD14", "AFhi", "AFlo"):
            add(
                k,
                "blood monocytes" if k == "CD14" else "BALF macrophages " + k,
                "COPD",
                "^Smoker",
                "COPD",
                "smoker",
                sel=pat("@cell type", k),
            )
    if g == 329964:
        title(
            "nasopharyngeal swab",
            "^AHAR",
            "^AH_",
            "adenoid hypertrophy with rhinitis",
            "adenoid hypertrophy",
        )
    if g == 114286:
        title("skin", "^PP", "^NN", "psoriasis")
    if g == 121239:
        title("PBMC", "_v0*1$", "^PBMC_Healthy", "SLE first visit")
    if g == 40263:
        dx("PBMC", "^psoriasis", "healthy", "psoriasis", sel=only("@drug treatment", "control"))
    if g == 54514:
        dx(
            "whole blood",
            "^sepsis",
            "healthy",
            "sepsis day 1",
            "healthy day 1",
            sel=pat("@group_day", "_D1$"),
        )
    if g == 80060:
        add("baseline", "whole blood", "^SJIA", "healthy", "sJIA", sel=only("@visit", "Day1_BL"))
        for k in ("Canakinumab", "Placebo"):
            add(
                k,
                "whole blood",
                "Day3",
                "Day1",
                k + " day 3",
                "baseline",
                key="@visit",
                pair=lambda r: r["@subject id"],
                sel=only("@treatment", k),
            )
    if g == 80496:
        dx("whole blood", "^sepsis$", "^healthy", "sepsis")
    if g == 63383:
        dx(
            "airway smooth muscle cells",
            "Asthmatic",
            "healthy",
            "asthma",
            sel=pat("@treatment", "BSA"),
        )
    if g in (75890, 185764):
        for k, d, i in [("PSO", "^Psoriasis", "06.01"), ("AD", "atopic dermatitis", "06.02")]:
            add(k, "skin", d, "^Healthy", k, dx=i)
    if g in (128314, 142807):
        dx(
            "skin",
            "Dermatomyositis",
            "Healthy",
            "dermatomyositis",
            unique=(lambda r: r["donor_id"]) if g == 142807 else None,
        )
    if g == 59019:
        dx("PBMC", "asthma", "healthy", "asthma", sel=only("@treatment", "none"))
    if g == 106087:
        dx("blood neutrophils", "psoriasis", "healthy", "psoriasis")
    if g == 40033:
        dx("bone marrow MSC", "psoriasis", "healthy", "psoriasis")
    if g == 58430:
        dx("blood T cells", "^Non-depressive", "healthy", "asthma without depression")
    if g == 134544:
        dx(
            "whole blood",
            "asthma",
            "healthy",
            "asthma",
            sel=lambda r: "Week Starting" in r["title"] or "healthy" in r["disease_raw"],
        )
    if g == 74075:
        dx("induced sputum", "^asthmatic", "healthy", "asthma", unique=lambda x: x["@ID"])
    if g == 72625:
        dx("duodenal biopsy", "celiac", "healthy", "celiac")
    if g == 134347:
        dx("blood", "^sepsis", "healthy", "sepsis")
    if g == 149050:
        for k in ("cMo", "T cells", "PMN", "pDC", "B cells"):
            add(
                k.replace(" ", ""),
                "blood " + k,
                "^systemic",
                "healthy",
                "SLE",
                sel=lambda r: r["@cell type"] == k and r["@visit number"] == "1",
                unique=lambda r: r["@patientid"],
            )
    if g == 122616:
        title("synovial fibroblasts", "^RA", "^NOR", "RA", "trauma")
    if g == 175913:
        dx("blood monocytes", "SLE", "HC", "SLE")
    if g == 157020:
        title("ileum fistula", "^F[0-9]+_CD", "^F[0-9]+_Non", "CD", "non-CD")
    if g == 159091:
        title(
            "bronchial tissue",
            "after 1st",
            "at baseline",
            "after first treatment",
            "baseline",
            pair=idhead,
        )
    if g == 101720:
        for k, t in [("B", "bronchi"), ("N", "nose")]:
            add(
                k,
                t,
                "^" + k + "[.]R",
                "^" + k + "[.]C",
                "rhinitis",
                "healthy",
                key="title",
                dx="03.05",
            )
    if g == 116486:
        dx("pediatric blood", "^AD", "^Normal", "AD", "normal")
    if g == 109248:
        dx("skin", "^Psoriasis", "SkinControl", "psoriasis", "skin control")
    if g == 226244:
        dx(
            "skin",
            "^Psoriasis",
            "Control",
            "psoriasis",
            "control",
            sel=only("@treatment", "Pretreatment"),
        )
    if g == 110008:
        dx("ascending aorta", "^CAD with", "^CAD$", "CAD with RA", "CAD")
    if g == 100786:
        for k, t in [("BM", "bone marrow monocytes"), ("PB", "blood monocytes")]:
            add(k, t, "^RA_", "^OA_", "RA", "OA", key="title", sel=pat("title", "_" + k + "$"))
    if g in (141934, 142049):
        dx(
            "blood T cells" if g == 141934 else "blood B cells",
            "^Rheumatoid",
            "^Disease control",
            "RA",
            "disease control",
            key="source_name",
            block="Newcastle_early_arthritis",
        )
    if g == 15573:
        dx("PBMC", "^Rheumatoid", "^Control", "RA", "control")
    if g == 172188:
        dx(
            "synovium",
            "Week 16",
            "Week 0",
            "abatacept week 16",
            "baseline",
            key="@time point",
            pair=lambda x: x["@patient"],
        )
    if g == 176440:
        dx(
            "CD4 T cells",
            "after",
            "before",
            "methotrexate month 3",
            "baseline",
            key="@treatment",
            pair=lambda x: x["@individual"],
        )
    if g == 224842:
        title("PBMC", "^abt_responder", "^abt_nonresponder", "abatacept response", "nonresponse")
    if g == 24742:
        title(
            "synovium",
            " T12$",
            " T0$",
            "rituximab week 12",
            "baseline",
            pair=lambda x: x["title"].split(" ")[0],
        )
    if g == 27390:
        dx("bone marrow mononuclear cells", "^rheumatoid", "^osteo", "RA", "OA")
    if g == 29746:
        for k, d in [("OA", "^OASF"), ("healthy", "^HSF")]:
            add(k, "synovial fibroblasts", "^RASF", d, "RA", k)
    if g == 65010:
        for k in sorted({x["@cell type"] for x in s}):
            add(k.replace(" ", ""), k, "rheumatoid", "healthy", "RA", sel=only("@cell type", k))
    if g == 7669:
        title("synovial fibroblasts", "_RA_", "_OA_", "RA", "OA")
    if g == 93776:
        for k in sorted({x["@cell type"] for x in s}):
            add(
                k.replace("+", "pos").replace("-", "neg").replace(".", "_"),
                "blood " + k,
                "rheumatoid",
                "healthy",
                "RA",
                sel=only("@cell type", k),
                unique=lambda x: x["title"].split("(")[-1],
            )
    if g == 17755:
        for k, t, i, u in [
            ("RA", "^rheum", "01.01", "healthy indiv"),
            ("SLE", "^systemic lupus", "01.02", "healthy indiv"),
            ("sJIA", "^systemic-onset", "01.11", "healthy child"),
        ]:
            add(
                k,
                "peripheral blood cells",
                t,
                u,
                k,
                "healthy child" if k == "sJIA" else "healthy individual",
                dx=i,
            )
    if g == 72326:
        dx(
            "whole blood",
            "^SLE$",
            "^Healthy control of SLE",
            "SLE",
            "healthy control of SLE cohort",
            sel=lambda x: bool(re.search("V1$", x["title"])) or x["disease_raw"] != "SLE",
        )
    if g == 112943:
        dx(
            "kidney",
            "^Lupus",
            "^Kidney Control",
            "lupus nephritis",
            "kidney control",
            key="@tissue",
            dx="07.02",
        )
    if g == 81622:
        for i, k, label in [
            ("01.02", "^SLE patient-", "SLE"),
            ("07.02", "^SLE patient with", "LN"),
        ]:
            add(label, "PBMC", k, "^normal", label, "normal", key="title", dx=i)
    if g == 18781:
        dx("peripheral blood", "Axial", "control", "axial spondyloarthropathy", "control")
    if g == 25101:
        dx("blood", "^Ankylosing", "^Normal", "AS", "normal")
    if g == 143153:
        dx(
            "minor salivary gland memory CD4 T cells",
            "^Primary",
            "^non-",
            "pSS",
            "non-SS",
            key="@aecg disease classification",
        )
    if g == 23117:
        dx("minor salivary gland", "^(early|moderate|advanced)", "^non-SS", "SS", "non-SS")
    if g == 40568:
        title("labial salivary gland", "Sjögren", "healthy", "SS")
    if g == 40611:
        dx("parotid gland", "^pSS", "^Control", "pSS", "control")
    if g == 48378:
        dx("PBMC", "^Sj", "^healthy", "SS")
    if g == 51092:
        title("whole blood", "^case", "^control", "SS", "control")
    if g in (93683, 94510):
        header = "@cell type" if g == 93683 else "@celltype"
        for k in sorted({x[header] for x in s}):
            add(
                k.replace(" ", ""),
                k,
                "^pSS",
                "^HC",
                "pSS",
                sel=only(header, k),
                block="SS_sorted_CD4_CD8",
            )
    if g == 97614:
        dx("salivary gland epithelial cells", "^Patient", "^Sicca", "pSS", "sicca")
    if g == 130953:
        dx(
            "whole blood",
            "^systemic",
            "^control",
            "systemic sclerosis pretreatment",
            "control",
            sel=pat("@visit number", "Pre-Trt|^0$"),
        )
    if g == 179153:
        dx("peripheral blood cells", "^systemic", "^control", "systemic sclerosis", "control")
    if g == 33463:
        dx("PBMC", "Scleroderma only", "control", "scleroderma only", "control")
    if g == 63903:
        dx("sorted CD8 T cells", "^systemic", "^healthy", "systemic sclerosis")
    if g == 76807:
        dx("skin", "^limited", "^normal", "limited systemic sclerosis", "normal")
    if g in (128470, 39454):
        for key, k, i in [("PM", "^Poly", "01.06"), ("DM", "^Dermato", "01.07")]:
            add(key, "skeletal muscle", k, "^Normal", key, "normal", dx=i)
    if g == 66545:
        for k in ("vein", "artery"):
            add(k, k, "^Crohn", "^nonIBD", "CD", "non-IBD", sel=pat("title", k))
    if g == 95095:
        add(
            "paired",
            "intestinal tissue",
            "^involved$",
            "^uninvolved$",
            "involved",
            "uninvolved",
            key="@site",
            pair=lambda x: x["@individual id"],
        )
        add(
            "CD",
            "intestinal tissue",
            "^CD_involved",
            "^Normal_control",
            "CD involved",
            "normal",
            key="title",
        )
    if g == 126124:
        for k, t in [("colon", "colon biopsy"), ("blood", "peripheral whole blood")]:
            for tag, j, i in [("CD", "^Crohn", "02.01"), ("UC", "^UC", "02.02")]:
                add(
                    k + "_" + tag,
                    t,
                    j,
                    "^Control$",
                    tag,
                    "control",
                    key="@disease type",
                    sel=only("@tissue", t),
                    dx=i,
                )
    if g == 179285:
        for k, t, i in [("CD", "Crohn", "02.01"), ("UC", "Ulcerative", "02.02")]:
            for site in ["Ileum", "Colon"] if k == "CD" else ["Colon"]:
                add(
                    site + "_" + k,
                    site,
                    "^Inflamed",
                    "^Uninflamed",
                    k + " inflamed",
                    k + " uninflamed",
                    key="@inflammation",
                    sel=lambda x: x["@tissue"] == site and t in x["disease_raw"],
                    pair=idhead,
                    note="patient prefix and same organ",
                )
    if g == 3365:
        for k, ix, d in [("CD", "Crohn", "02.01"), ("UC", "Ulcerative", "02.02")]:
            add(k, "PBMC", ix, "Normal", k, "normal", key="source_name", dx=d)
    if g == 119600:
        for k, t, i in [
            ("CD", "^Crohn", "02.01"),
            ("UC", "^Ulcerative", "02.02"),
            ("PBC", "^primary biliary", "02.05"),
        ]:
            add(
                k,
                "whole blood",
                t,
                "^control",
                k + " adult",
                "adult control",
                sel=only("@age group", "adult"),
                dx=i,
            )
    if g == 114527:
        add(
            "baseline",
            "intestinal tissue",
            "before receiving",
            "healthy",
            "UC before glucocorticoids",
            "healthy",
            key="@group",
        )
        add(
            "response",
            "intestinal tissue",
            "a good response",
            "a poor response",
            "pretreatment responder",
            "pretreatment nonresponder",
            key="@group",
        )
    if g == 42911:
        dx("colon mucosa", "Ulcerative", "normal", "UC", "normal")
    if g == 53306:
        add(
            "active",
            "colon",
            "colitis active",
            "healthy",
            "active UC",
            unique=lambda r: r["donor_id"] or r["sample_id"],
        )
        add(
            "paired",
            "colon",
            "colitis active",
            "colitis inactive",
            "active",
            "inactive",
            pair=lambda x: x["@patient"],
        )
    if g == 106656:
        title(
            "gastric biopsy",
            "^Follicular",
            "^Chronic",
            "follicular gastritis",
            "chronic gastritis",
            block="gastric_follicular_source_review",
        )
    if g == 116312:
        dx(
            "gastric biopsy",
            "^Follicular",
            "^Chronic",
            "follicular gastritis",
            "chronic atrophic gastritis",
            block="gastric_follicular_source_review",
        )
    if g == 159676:
        for k, lab, ix in [
            ("AIH", "^Autoimmune", "02.04"),
            ("PBC", "^Primary biliary", "02.05"),
            ("NASH", "^Non alcoholic", "02.06"),
        ]:
            add(k, "liver", lab, "^Liver tissue healthy", k, dx=ix, key="@condition")
    if g == 48452:
        dx("liver", "^Nash", "^control", "NASH", "control")
    if g == 63067:
        dx("liver", "^non-alcoholic", "^healthy", "NASH")
    if g == 89632:
        dx("liver", "^NASH", "^HC", "NASH")
    if g == 112102:
        dx("intestinal mucus", "^CeD", "^control", "celiac", "control")
    if g == 185658:
        dx(
            "bronchial epithelial cells",
            "^asthma",
            "^healthy",
            "asthma",
            sel=only("@time", "DAY4"),
            note="day 4",
        )
    if g == 2125:
        dx("alveolar macrophages", "asthmatic", "nonsmoker", "asthma", "nonsmoker")
    if g == 22528:
        dx("alveolar macrophages", "asthma", "normal", "asthma", "normal")
    if g == 27335:
        for k in ("Airway", "Distal"):
            add(
                k,
                k + " fibroblasts",
                "^asthma",
                "^normal",
                "asthma",
                "normal",
                sel=pat("source_name", "^" + k),
            )
    if g == 27876:
        dx("peripheral blood", "^asthma", "^normal", "asthma", "normal")
    if g == 287879:
        dx("whole blood", "^asthma", "^control", "asthma", "control")
    if g == 35571:
        dx("peripheral blood", "^asthma", "^non-asthma", "asthma", "non-asthma")
    if g == 35643:
        dx(
            "airway smooth muscle",
            "^asthma",
            "^healthy",
            "asthma",
            sel=pat("source_name", "unstimulated"),
        )
    if g == 40887:
        dx(
            "blood CD4 cells",
            "^allergic",
            "^healthy",
            "allergic asthma",
            block="childhood_asthma_4088",
        )
    if g == 40888:
        dx(
            "peripheral blood",
            "asthmatic",
            "^healthy",
            "asthma",
            sel=pat("@stimulation", "no stimulation"),
            block="childhood_asthma_4088",
        )
    if g == 41649:
        dx(
            "bronchial biopsy",
            "^allergic",
            "^non allergic",
            "allergic asthma",
            "nonallergic nonasthmatic",
        )
    if g == 41861:
        for k, t in [("LAE", "bronchial brushing"), ("NS", "nasal scrape")]:
            add(k, t, "^asthma", "^control", "asthma", "control", sel=pat("title", "^" + k + "_"))
    if g in (41862, 41863):
        dx(
            "nasal scrape" if g == 41862 else "sputum",
            "^asthma",
            "^control",
            "asthma",
            "control",
            block="asthma_R_41862_41863",
        )
    if g == 43696:
        dx("bronchial epithelial cells", "asthma", "^control", "asthma", "control")
    if g in (76225, 76226):
        dx(
            "bronchial biopsy" if g == 76225 else "epithelial brushing",
            "^severe",
            "^moderate",
            "severe asthma",
            "moderate asthma",
            block="asthma_severity_U_BIOPRED",
        )
    if g == 112811:
        title("whole blood", "^COPD", "_pre$", "COPD", "HVT pre")
    if g == 123129:
        dx(
            "airway basal cells",
            "^COPD",
            "^non-COPD",
            "COPD",
            "smoker without COPD",
            sel=only("@genotype", "control knockdown"),
        )
    if g == 137557:
        for k, t in [
            ("Basal", "Basal cells"),
            ("Differentiated", "Mucociliary-differentiated cell cultures"),
        ]:
            add(
                k,
                t,
                "^end-stage",
                "healthy",
                "end-stage COPD",
                "healthy nonsmoker",
                sel=only("@cell type", t),
            )
    if g == 146560:
        dx(
            "blood monocytes",
            "^COPD Smokers",
            "^Control Smokers",
            "COPD smokers",
            "control smokers",
        )
    if g == 16972:
        dx(
            "alveolar macrophages",
            "^COPD",
            "^control",
            "COPD",
            "control",
            sel=only("source_name", "alveolar macrophage"),
        )
    if g in (27536, 27543):
        dx(
            "skeletal muscle",
            "^chronic",
            "healthy",
            "sedentary COPD",
            "sedentary healthy",
            sel=only("@exercise state", "sedentary"),
            block="COPD_muscle_275",
        )
    if g == 55962:
        dx(
            "blood leukocytes",
            "COPD",
            "healthy",
            "COPD smoker",
            "healthy smoker",
            sel=only("@smoking status", "Smoker"),
        )
    if g == 56767:
        for k in ("CD4", "CD8", "CD14"):
            add(k, "blood " + k, "COPD", "^Smoker", "COPD", "smoker", sel=only("@cell marker", k))
    if g == 117935:
        dx("blood B cells", "^multiple", "^healthy", "MS")
    if g == 17393:
        dx("PBMC", "^multiple", "^healthy", "MS")
    if g == 37750:
        add(
            "baseline",
            "plasmacytoid dendritic cells",
            "^MS",
            "^control",
            "MS",
            "control",
            sel=only("@agent", "untreated"),
        )
        add(
            "IFN",
            "plasmacytoid dendritic cells",
            "after treatment",
            "before treatment",
            "IFN-beta",
            "baseline",
            key="title",
            pair=lambda x: x["title"].split(" (")[0],
        )
    if g == 43591:
        dx("blood T cells", "^multiple", "^control", "MS", "control")
    if g == 66988:
        dx("unstimulated cells", "^multiple", "^healthy", "MS", sel=only("@treatment", "None"))
    if g == 83670:
        dx("brain white matter", "^MS", "^healthy", "MS normal-appearing", "neurologically normal")
    if g == 28829:
        dx("carotid artery", "^advanced", "^early", "advanced plaque", "early plaque")
    if g == 43292:
        title(
            "carotid artery",
            "Atheroma plaque",
            "Macroscopically",
            "atheroma",
            "adjacent intact",
            pair=lambda x: x["title"].split(",")[0],
        )
    if g in (145304, 68937):
        dx("skin" if g == 145304 else "epidermis", "^psoriasis", "^control", "psoriasis", "control")
    if g == 161683:
        dx(
            "skin",
            "^lesional",
            "^non-lesional",
            "lesion",
            "nonlesion",
            pair=lambda x: x["title"].split()[1],
        )
    if g == 18686:
        dx(
            "skin",
            "^lesional",
            "^non-lesional",
            "lesion",
            "nonlesion",
            pair=lambda x: re.search("P *[0-9]+", x["title"])[0],
        )
    if g == 153007:
        for k, lab, i in [("PsO", "^Psoriasis", "06.01"), ("AD", "^Atopic", "06.02")]:
            add(
                k,
                "skin",
                "^TRUE",
                "^FALSE",
                "lesion",
                "nonlesion",
                key="@lesion",
                sel=pat("@diagnosis", lab),
                pair=idhead,
                dx=i,
            )
    if g == 174582:
        dx("skin", "^acute", "^n/a", "acute AD", "normal", key="@disease state")
    if g == 53146:
        dx("skin", "^vitiligo", "^control", "vitiligo", "control")
    if g == 90880:
        dx("PBMC", "Vitiligo", "Normal", "vitiligo")
    if g == 135004:
        dx("skin", "^pemphigus", "^healthy", "pemphigus")
    if g == 147586:
        dx("hair follicle stem cells", "^hidrad", "^healthy", "hidradenitis")
    if g in (115857, 116626):
        dx(
            "kidney biopsy",
            "^IgAN",
            "^living",
            "IgA nephropathy",
            "living donor",
            block="IgAN_kidney_115857_116626",
        )
    if g == 58539:
        dx("blood monocytes", "Affected", "Healthy", "IgA nephropathy")
    if g == 11783:
        dx("bladder biopsy", "^IC, non-ulcer", "^no$", "IC nonulcer", "healthy")
    if g == 17504:
        dx(
            "endometrial stromal culture",
            "^endometriosis",
            "^no endo",
            "endometriosis",
            "control",
            sel=only("@treatment group", "control"),
        )
    if g == 23339:
        dx(
            "endometrial tissue",
            "^endometrioma",
            "^control",
            "endometrioma",
            "control endometrium",
            note="site and disease confounded",
        )
    if g == 47360:
        dx(
            "eutopic endometrial stromal cells",
            "^endometriosis",
            "^non-",
            "endometriosis",
            "non-endometriosis",
            sel=only("tissue_raw", "eutopic endometrium"),
        )
    if g == 156993:
        dx(
            "PBMC",
            "^Periodontitis",
            "^Healthy",
            "periodontitis",
            key="source_name",
            note="exclude groups labeled dyslipidemia or diabetes",
        )
    if g == 77361:
        dx(
            "conjunctiva",
            "^Inflamed",
            "^Control",
            "inflamed pemphigoid",
            "control",
            sel=pat("source_name", "whole tissue"),
        )
    if g == 13205:
        title("skeletal muscle", "^Muscle septic", "control", "septic", "control")
    if g == 13904:
        title(
            "whole blood",
            "^Septic Shock_day1$",
            "^Control",
            "pediatric septic shock day 1",
            "control",
            block="pediatric_sepsis_Wong",
        )
    if g == 142255:
        dx(
            "whole blood",
            "^Yes",
            "^No",
            "ACLF with sepsis",
            "ACLF without sepsis",
            sel=only("@stage of cirrhosis", "ACLF"),
            key="@sepsis",
        )
    if g == 168440:
        dx("blood", "^sepsis", "^systemic", "sepsis", "SIRS", block="sepsis_168440_168442")
    if g in (26378, 26440, 66099):
        dx(
            "whole blood",
            "^septic",
            "control",
            "pediatric septic shock",
            "control",
            sel=(lambda r: r.get("@icu_day") == "1" or r["disease_raw"] == "Control")
            if g == 66099
            else lambda r: True,
            block="pediatric_sepsis_Wong",
        )
    if g == 32707:
        title("whole blood", "_Sepsis Day 0$", "untreated", "sepsis day 0", "untreated")
    if g == 46955:
        title("blood monocytes", "sepsis-basal", "(healthy|control)-basal", "sepsis", "healthy")
    if g == 48080:
        dx(
            "blood",
            "^(Septic|Severe)",
            "^Healthy",
            "sepsis day 0",
            sel=lambda r: "D7" not in r.get("@time point", ""),
        )
    if g == 66890:
        dx("blood", "^sepsis with", "^sepsis alone", "sepsis with ARDS", "sepsis alone")
    if g == 69528:
        dx(
            "whole blood",
            "^patients with sepsis",
            "^Uninfected hea",
            "sepsis",
            "uninfected healthy",
            key="source_name",
        )
    if g == 74224:
        dx("peripheral blood", "^Sepsis", "^post-surgical", "sepsis", "postsurgical")
    if g == 79962:
        dx("heart", "^septic", "^nonfailing", "septic cardiomyopathy", "nonfailing")
    if g == 8121:
        title(
            "whole blood",
            "SepticShock_Day1_",
            "Control",
            "pediatric septic shock day 1",
            "control",
            block="pediatric_sepsis_Wong",
        )
    if g == 9692:
        dx(
            "whole blood",
            "septic shock",
            "normal",
            "pediatric septic shock",
            "normal",
            key="source_name",
            block="pediatric_sepsis_Wong",
        )
    if g == 9960:
        title("PBMC", "^Sepsis", "^Control", "sepsis", "control")
    if g == 100297:
        dx("optic chiasm", "^MS", "^healthy", "MS")
    if g == 100624:
        dx(
            "peripheral blood cells",
            "^steroid",
            "^healthy",
            "asthma",
            sel=only("@culturing time", "none"),
        )
    if g == 103500:
        dx("whole blood", "^Systemic onset", "^healthy pediat", "sJIA", "healthy pediatric")
    if g == 104468:
        for t in ("bronchial epithelia", "PBMC", "nasal epithelia"):
            add(t.split()[0], t, "Asthma", "normal", "asthma", "normal", sel=only("@cell type", t))
    if g == 106358:
        title(
            "skin",
            "WEEK 24",
            "BASELINE",
            "placebo week 24",
            "baseline",
            pair=lambda x: x["title"].split("_")[-1],
        )
    if g == 107105:
        for k in sorted(set(x["title"].split(" ")[0] for x in s)):
            add(
                k,
                "synovial fibroblasts " + k,
                "^RA$",
                "^OA$",
                "RA",
                "OA",
                sel=pat("title", "^" + k + " "),
            )
    if g == 110174:
        dx("whole blood", "^SLE", "^control", "SLE", "control")
    if g == 112809:
        dx(
            "PBMC",
            "^T56",
            "^T0",
            "day 56",
            "baseline",
            key="@time_point",
            pair=lambda x: x["@patient id"],
        )
    if g == 115390:
        dx(
            "colon",
            "^Crohn",
            "^Healthy",
            "CD at baseline",
            "non-IBD",
            sel=pat("@week of hsct treatment", "^w0$|^C$"),
            unique=lambda x: x["donor_id"],
        )
    if g == 117239:
        add(
            "lesional",
            "skin",
            "^Lesional",
            "^Non-lesional",
            "lesion",
            "nonlesion",
            key="@tissue",
            sel=only("@timepoint", "Baseline"),
            pair=lambda x: x["title"].split(".")[0],
        )
        for k in ["Etanercept", "Ustekinumab 90 mg", "Ustekinumab 45 mg"]:
            add(
                k.replace(" ", ""),
                "skin",
                "^Week 12",
                "^Baseline",
                k + " week 12",
                "baseline",
                key="@timepoint",
                sel=lambda x: x["@tissue"] == "Lesional" and x["@treatment"] == k,
                pair=lambda x: x["title"].split(".")[0],
            )
    if g == 125818:
        dx("PBMC", "^IgAN", "healthy", "IgA nephropathy")
    if g == 127773:
        dx(
            "bronchial epithelium",
            "^Asthma",
            "healthy",
            "asthma",
            sel=only("@nanoparticle", "Air"),
            unique=lambda x: x["@donor"],
        )
    if g == 131761:
        dx(
            "peripheral blood",
            "^septic shock",
            "^non-septic shock",
            "septic shock",
            "nonseptic shock",
        )
    if g == 135223:
        for k, c, i in [("CD", "^Crohn", "02.01"), ("UC", "^Ulcerative", "02.02")]:
            add(k, "macrophages", c, "^healthy", k, dx=i)
    if g == 137141:
        title("skin", "^Skin_HS_LS_", "^Skin_Control", "HS lesion", "control")
    if g == 137143:
        for k in ("CD14", "CD8", "CD4"):
            add(
                k,
                "blood " + k,
                "^Multiple",
                "^Healthy",
                "MS",
                "healthy",
                sel=lambda x: x["@cell type"].startswith(k + "+")
                and x["@disease subtypes"] in ("RR", "PP", "SP", "NA"),
            )
    if g == 137268:
        title("induced sputum", "^Sputum Asthma", "^Sputum Healthy", "asthma")
    if g == 143754:
        dx(
            "pancreatic head",
            "^Chronic Panc",
            "^Adjacent Normal",
            "chronic pancreatitis",
            "tumor-adjacent normal",
            note="comparator is not healthy tissue",
        )
    if g == 144302:
        dx("lung", "^Eosinophilic", "control", "EGPA", "control")
    if g == 144390:
        dx("blood cells", "^Systemic", "^healthy", "SLE", key="source_name")
    if g == 147878:
        dx("endobronchial biopsy", "asthma", "healthy", "asthma")
    if g == 159225:
        dx("leukocytes", "multiple", "healthy", "MS")
    if g == 16161:
        dx("skin", "^atopic", "normal", "AD", "normal", dx="06.02")
    if g == 17114:
        title("PBMC", "_BD_", "_Control_", "Behcet", "control")
    if g == 177044:
        dx("whole blood", "^UC$", "^Control$", "UC", "control")
    if g == 181549:
        dx(
            "skin",
            "^systemic",
            "^control",
            "systemic sclerosis",
            "control",
            sel=only("@sample number within subject", "1"),
        )
    if g in (182503, 182797):
        dx(
            "PBMC" if g == 182503 else "nasal biopsy",
            "^adult-onset",
            "healthy",
            "adult-onset asthma",
            block="adult_asthma_182503_182797",
        )
    if g == 184898:
        dx(
            "resting naive CD4 T cells",
            "^Granulomatosis",
            "healthy",
            "GPA",
            sel=only("@treatment", "rested"),
        )
    if g == 185047:
        dx(
            "blood",
            "^SLE",
            "healthy",
            "SLE at week 0",
            sel=lambda x: x.get("@time point") == "Dose 1 on Week 0"
            or x["disease_raw"] == "Healthy",
        )
    if g == 18885:
        for k in ("PBMC", "PMN"):
            add(
                k,
                k,
                "Wegener",
                "Normal",
                "GPA",
                "normal",
                key="source_name",
                sel=pat("source_name", "^" + k),
            )
    if g == 201827:
        add(
            "lesional",
            "skin",
            "^LS$",
            "^NL$",
            "lesion",
            "nonlesion",
            key="@tissue",
            pair=lambda x: x["title"].split(".")[-1],
            sel=only("@timepoint", "BL"),
        )
        for k in ("Secukinumab", "Placebo"):
            add(
                k,
                "skin",
                "^W12",
                "^BL$",
                k + " week 12",
                "baseline",
                key="@timepoint",
                pair=lambda x: x["title"].split(".")[-1],
                sel=lambda x: x["@treatment"] == k and x["@tissue"] == "LS",
            )
    if g == 205751:
        dx("peripheral blood", "^Vitilogo", "^heathly", "vitiligo")
    if g == 206364:
        title(
            "liver", "pediatric autoimmune", "pediatric normal", "pediatric AIH", "pediatric normal"
        )
    if g == 20864:
        dx("peripheral blood", "^systemic", "healthy", "SLE")
    if g == 210797:
        dx("platelets", "^non-viral", "^healthy", "nonviral sepsis")
    if g == 212787:
        dx("endometrium", "^endometriosis", "^control", "endometriosis", "control")
    if g == 213842:
        dx("synovial tissue", "^Rheumatoid", "^healthy", "RA", sel=pat("title", "_Input$"))
    if g == 214334:
        dx("brain white matter", "MS$", "^control", "MS", "control")
    if g == 21959:
        dx(
            "synovial fibroblasts",
            "^Rheumatoid",
            "^healthy",
            "RA",
            sel=pat("source_name", "normoxia"),
        )
    if g == 230524:
        dx("colonic biopsy", "^Crohn", "^NC$", "CD", "NC", sel=only("@dysplasia now", "No"))
    if g == 231691:
        dx(
            "blood",
            "^systemic",
            "^normal",
            "systemic sclerosis",
            "normal",
            block="SSc_231691_231692",
        )
    if g == 23552:
        dx("sinonasal tissue", "^Asthmatic", "^Normal", "asthmatic CRS", "normal", dx="03.06")
    if g == 236713:
        dx(
            "blood leukocytes",
            "^sepsis",
            "^SIRS$",
            "sepsis day 1",
            "SIRS day 1",
            sel=pat("source_name", "Day: 1$"),
            unique=lambda x: x["@patient id"],
        )
    if g == 236924:
        dx("joint tissue", "^RA$", "^OA$", "RA", "OA")
    if g == 252637:
        title("nasal brushing", "^asthma", "^healthy", "asthma")
    if g == 27011:
        dx("airway cells", "asthma", "healthy", "asthma", key="source_name")
    if g == 271161:
        dx("serum exosomes", "^RA$", "^Normal", "RA", "normal")
    if g == 282218:
        dx("whole blood", "^rheumatoid", "control", "RA", "control")
    if g == 298367:
        dx("PBMC", "^acute wheeze", "^control", "acute wheeze or asthma", "control")
    if g == 30153:
        dx("sorted B cells", "^Systemic lupus", "^control", "SLE", "control")
    if g == 31773:
        for t in ("CD4", "CD8"):
            add(
                t,
                "blood " + t + " T cells",
                "_severe_",
                "_healthy",
                t + " severe asthma",
                "healthy",
                key="source_name",
                sel=pat("source_name", "^" + t),
            )
    if g == 324136:
        dx("whole blood", "^COPD", "^Smoker Control", "COPD", "smoker", block="COPD_ECLIPSE")
    if g == 34248:
        title(
            "skin",
            "-LS$",
            "-NL$",
            "lesion",
            "nonlesion",
            pair=lambda x: x["title"].rsplit("-", 1)[0],
        )
    if g == 40996:
        dx(
            "airway smooth muscle",
            "post-pred",
            "pre-pred",
            "after steroid",
            "before steroid",
            key="@treatment",
            pair=lambda x: x["@subject"],
        )
    if g == 41662:
        title(
            "skin",
            " lesional",
            " non-lesional",
            "lesion",
            "nonlesion",
            pair=lambda x: x["title"].split(" ")[0],
            block="psoriasis_41662_41663",
        )
    if g == 41663:
        title(
            "skin",
            "-LS$",
            "-NL$",
            "lesion",
            "nonlesion",
            pair=lambda x: x["title"].rsplit("-", 1)[0],
            block="psoriasis_41662_41663",
        )
    if g == 42057:
        dx("PBMC", "^COPD", "^control", "COPD", "control", key="source_name")
    if g == 44037:
        for k, t in [("bronchial", "bronchial epithelium"), ("nasal", "nasal epithelium")]:
            add(
                k,
                t,
                "rhinitis",
                "healthy",
                "rhinitis",
                "healthy",
                key="source_name",
                sel=pat("source_name", "^" + k),
                dx="03.05",
            )
    if g == 44960:
        dx(
            "diluent challenge",
            "^seasonal",
            "^healthy",
            "seasonal rhinitis",
            sel=only("@treatment", "diluent"),
            block="rhinitis_44960_60677",
        )
    if g == 45923:
        dx("PBMC", "^systemic", "healthy", "SLE", sel=only("@treatment", "none"))
    if g == 46907:
        dx("monocytes", "pediatric", "healthy", "pediatric SLE")
    if g == 47460:
        dx("lung", "^Chronic Obstru", "^Control", "COPD", "control", block="lung_LTRC")
    if g == 47751:
        title("skin", "_PP_day0", "_PN_day0", "lesion", "nonlesion", pair=lambda x: x["@patient"])
    if g == 48780:
        dx(
            "synovium",
            "^Inf$",
            "^Non-inf$",
            "RA inflamed",
            "RA noninflamed",
            key="@inflammation",
            sel=only("@batch", "1"),
        )
    if g == 52139:
        title(
            "white matter",
            "periplaque",
            "normal appearing",
            "MS periplaque",
            "MS normal-appearing",
            pair=lambda r: r["title"].split(" ")[0],
        )
    if g == 53552:
        title(
            "skin",
            "_lesional_pre-dose",
            "_non-lesional_pre-dose",
            "lesion",
            "nonlesion",
            pair=idhead,
        )
    if g == 57148:
        dx("lung", "^COPD", "^normal", "COPD", "normal")
    if g == 57183:
        dx("whole blood", "^systemic juv", "healthy", "sJIA")
    if g == 57225:
        dx(
            "skin",
            "^psoriasis",
            "control",
            "psoriasis",
            "control",
            unique=lambda x: x["donor_id"] or x["sample_id"],
        )
    if g == 57560:
        dx("bladder biopsy", "^interstitial", "control", "IC", "control")
    if g == 59071:
        for k, i in [("UC", "02.02"), ("CD", "02.01")]:
            add(
                k,
                "colon",
                "^" + k + "_colon_active",
                "^control",
                k + " active",
                "control",
                key="title",
                dx=i,
            )
    if g == 60677:
        dx(
            "PBMC",
            "^allergic",
            "^healthy",
            "allergic rhinitis",
            sel=only("@stimulation", "Diluent"),
            block="rhinitis_44960_60677",
        )
    if g == 67652:
        for k in ("Adult", "Elder"):
            add(k, "blood", "with sep", "healthy", k + " sepsis", key="title", sel=pat("title", k))
    if g == 69063:
        dx(
            "peripheral blood",
            "^sepsis",
            "healthy",
            "sepsis",
            sel=lambda x: x.get("@time point") == "T0"
            or bool(re.search("Healthy", x["disease_raw"])),
            note="study composition may differ",
        )
    if g == 69967:
        title(
            "skin", ",LS,Day 0$", ",NL,Day 0$", "lesion", "nonlesion", pair=lambda x: x["@patient"]
        )
    if g == 69967:
        for k in ("Tofacitinib", "Placebo"):
            add(
                k,
                "skin",
                "^Week 12",
                "^Day 0",
                k + " week 12",
                "baseline",
                key="@time",
                pair=lambda x: x["@patient"],
                sel=lambda x: x["@treatment"] == k and x["@tissue"] == "lesional",
            )
    if g == 70469:
        for k in ("FlaX", "Fla2", "YidX"):
            add(k, "peripheral blood " + k, "^Crohn", "^healthy", "CD", sel=only("@antigen", k))
    if g == 71220:
        dx("whole blood", "^COPD", "^control", "COPD", "control", block="COPD_ECLIPSE")
    if g == 72748:
        dx("blood", "^Guillain", "^healthy", "Guillain-Barre syndrome")
    if g == 74986:
        title("airway cells", "ASTHMA", "^HEALTHY", "asthma")
    if g == 76885:
        dx(
            "skin",
            "^SSc",
            "^normal",
            "systemic sclerosis",
            "normal",
            unique=lambda x: x["donor_id"] or x["sample_id"],
        )
    if g == 77598:
        dx("purified cells", "^Multiple", "^healthy", "MS")
    if g == 78244:
        dx("blood CD4 T cells", "^Multiple", "^healthy", "MS", sel=pat("@stimulated with", "^none"))
    if g == 79704:
        title("skin", "^Skin_Plaque", "^Skin_Normal", "plaque psoriasis", "normal")
    if g == 80072:
        dx("synovial fibroblasts", "^RA_knee", "^RA_hip", "RA knee", "RA hip", key="source_name")
    if g == 83582:
        dx("skin", "^inverse", "^normal", "inverse psoriasis", "normal")
    if g == 93170:
        dx("blood", "^Primay", "^healthy", "PBC")
    if g == 103166:
        dx("nasal swab", "^Acute asthma", "^control", "acute asthma or wheeze", "control")
    if g == 110186:
        dx("PBMC", "^Crohn", "^healthy", "CD", sel=only("@treatment", "none"))
    if g == 110396:
        dx("blood", "^Systemic", "^healthy", "SLE")
    if g == 119136:
        for k in ("GPA", "EGPA"):
            add(k, "nasal brushing", "^" + k + "$", "^control", k, "control")
    if g in (123729, 123730):
        dx(
            "blood granulocytes" if g == 123729 else "blood NK cells",
            "^septic",
            "^SIRS",
            "septic shock",
            "SIRS",
            block="sepsis_123729_123730",
        )
    if g == 126307:
        dx("PBMC", "^SLE", "control", "SLE", "control")
    if g == 134025:
        dx("colonic mucosa", "^Ulcerative", "healthy", "UC")
    if g == 137218:
        dx(
            "skin",
            "^Lesional",
            "^Nonlesional",
            "lesion",
            "nonlesion",
            key="source_name",
            sel=only("@day", "0"),
            pair=lambda r: re.search("patient[0-9]+", r["title"])[0],
        )
    if g == 146088:
        dx("blood CD4 T cells", "^Systemic", "^healthy", "systemic sclerosis", key="@donor")
    if g == 160932:
        title("skin", "^P", "^N", "psoriasis", "normal")
    if g == 165934:
        title("blood", "^asthma", "^control", "asthma", "control")
    if g == 178351:
        dx(
            "peri-implant soft tissue",
            "^peri-implantitis",
            "^Healthy",
            "peri-implantitis",
            key="source_name",
        )
    if g == 190847:
        dx(
            "blood B cells",
            "^RRMS",
            "healthy",
            "RRMS",
            unique=lambda r: r["@subject identifier"],
            note="therapy may confound",
        )
    if g == 192867:
        dx("blood", "^Patient with pso", "control", "psoriasis", "control")
    if g == 193128:
        title(
            "skin",
            "[ ]lesional skin week 0$",
            "non-lesional skin week 0$",
            "lesion",
            "nonlesion",
            pair=lambda x: x["@patient_id"],
        )
    if g == 20881:
        for k in ("sigmoid", "descending"):
            add(
                k,
                k + " colon",
                "^crohn",
                "healthy",
                "CD",
                sel=pat("source_name", "^" + k),
                unique=lambda x: x["donor_id"] or x["sample_id"],
            )
    if g == 225904:
        dx(
            "neutrophils",
            "^Beh",
            "control",
            "Behcet",
            "control",
            sel=only("@treatment", "untreated"),
        )
    if g == 32591:
        for k in ("Tub", "Glom"):
            add(
                k, "kidney " + k, "^LN", "control", "LN", "control", sel=pat("title", "^" + k + "_")
            )
    if g == 35488:
        title("kidney tubulointerstitium", "IgAN", "(living|control|LD)", "IgAN", "control")
    if g == 66407:
        for k, i in [("CD", "02.01"), ("UC", "02.02")]:
            for t in ("sigmoideum", "rectum", "ileum", "ascendens"):
                add(
                    k + "_" + t,
                    t,
                    "^" + k + "$",
                    "^Control",
                    k,
                    "control",
                    dx=i,
                    sel=only("@tissue", t),
                    unique=lambda x: x["donor_id"] or idhead(x),
                )
    if g == 66845:
        dx("skeletal muscle", "^juvenile", "^normal", "juvenile DM", "normal")
    if g == 73674:
        dx(
            "EPC-derived endothelial cells",
            "^systemic",
            "^healthy",
            "systemic sclerosis",
            sel=only("@condition", "unstimulated"),
        )
write("design.tsv", jobs)
write(work / "samples.tsv", members)
write("design_holds.tsv", screen)
print("planned", len(jobs), len(set(x["project"] for x in jobs)), len(members))
