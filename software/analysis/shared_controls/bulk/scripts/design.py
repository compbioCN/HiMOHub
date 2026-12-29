from common import *
from sel import *
import json, re

work = Path(os.getenv("HIMO_WORK", "work"))
linear = {23586, 33774, 36700, 102133, 14580, 48958, 6475, 8581, 29133, 10406}
review = {int(x["accession"][3:]): x for x in read("matrix_review.tsv")}
staged = {int(x["project"][7:]): x for x in read("staged.tsv")}
jobs = []
members = []
for g in fn:
    if review[g]["status"] != "processed":
        continue
    if g in (224044, 87466):
        continue
    s = samples(g)
    p = "GEO/GSE" + str(g)
    h = (work / f"{g}.cols").read_text().splitlines()
    lookup = {}
    if g in (243173, 351251, 311923):
        lookup = {r["sample_id"]: r["label"] for r in read(work / f"{g}.key")}
    norm = lambda k: k.replace("_", "").lower() if g == 243173 else k
    hdr = [norm(x) for x in h]
    assert len(set(hdr)) == len(hdr)
    for x in s:
        t = x["title"]
        x["a"] = dict(a.split(": ", 1) for a in json.loads(x["characteristics_json"]) if ": " in a)
        key = lookup.get(x["sample_id"], x["sample_id"])
        if g in (285865, 121212):
            key = t
        if g == 199152:
            key = t + "_GeneCount"
        x["key"] = norm(key)

    def within(rule):
        return [x for x in s if rule(x)]

    def dx(label):
        return within(lambda r: r["disease_raw"] == label)

    def start(k):
        return within(lambda r: r["title"].startswith(k))

    def add(
        tag,
        disease,
        tissue,
        case,
        control,
        n1="case",
        n0="healthy",
        pair=None,
        unit="sample",
        adj="",
        role="tissue_check",
        note="",
    ):
        ctag = f"GSE{g}__" + tag
        if pair:
            d = {pair(x): x for x in case}
            e = {pair(x): x for x in control}
            assert len(d) == len(case) and len(e) == len(control)
            common = sorted(d.keys() & e.keys())
            case = [d[k] for k in common]
            control = [e[k] for k in common]
            if unit != "twin_pair":
                unit = "paired_person"
            adj = "pair"
            role = "paired"
            if len(d) != len(common) or len(e) != len(common):
                note += (" | " if note else "") + "complete pairs only"
        use = case + control
        assert min(len(case), len(control)) >= 3, (ctag, len(case), len(control))
        tech = "array" if g in arrays else "counts"
        assert len({x["sample_id"] for x in use}) == len({x["key"] for x in use}) == len(use)
        assert all(x["organism"] == "Homo sapiens" for x in use)
        (pl,) = {x["platform"] for x in use}
        block = cols("select block_id from split_guard where project=?", p)[0]
        if g in [48958, 75214, 102133]:
            block = "IBD_GPL6244_source_review"
        if g == 112366:
            block = cols("select block_id from split_guard where project=?", "GEO/GSE207022")[0]
            note += " | same trial as GSE207022, different tissue"
        if g in (48958, 102133):
            role = "sensitivity"
            note += " | probable overlap with GSE75214"
        if g in [36700, 153015]:
            block = "synovial_OA_review"
        for i, x in enumerate(use):
            assert x["key"] in hdr, (g, x["key"])
            age = x["age_raw"] or ""
            sex = x["sex"] or ""
            if "age" in adj:
                assert 0 < float(age) < 115
            if "sex" in adj:
                assert sex in ("F", "M")
            members.append(
                dict(
                    contrast=ctag,
                    sample_id=x["sample_id"],
                    arm="case" if i < len(case) else "control",
                    col=hdr.index(x["key"]) + 1,
                    age=age if "age" in adj else "",
                    sex=sex if "sex" in adj else "",
                    packyears=float(x["a"]["packyears"]) if "packyears" in adj else "",
                    pair="id" + str(i % len(case) + 1) if pair else "",
                )
            )
        jobs.append(
            dict(
                contrast=ctag,
                project=p,
                disease_id=disease,
                tissue=tissue,
                role=role,
                block_id=block,
                group1=n1,
                group0=n0,
                n1=len(case),
                n0=len(control),
                unit=unit,
                platform=pl,
                assay=tech,
                transform="log2(x+1)"
                if g in linear
                else ("source_log" if tech == "array" else "voom_TMM"),
                covariates=adj or "none",
                notes=note,
                file_id=staged[g]["file_id"],
            )
        )
        print(ctag, len(case), len(control), flush=True)

    if g == 23586:
        add(
            "affected_paired",
            "08.01",
            "gingiva",
            start("Perio_"),
            start("Healthy_"),
            "periodontitis site",
            "unaffected site",
            lambda x: x["title"].split("_")[-1],
            note="within CP patient by CP suffix; three pairs",
        )
    elif g == 27993:
        add(
            "pd_ligament",
            "08.01",
            "periodontal ligament",
            start("periodontitis"),
            start("healthy"),
            "periodontitis",
        )
    elif g == 43525:
        for site in ["Saliva", "Blood"]:
            sitegroup = lambda grp: within(
                lambda x: x["source_name"] == site and x["disease_raw"] == grp
            )
            for label in ["Chronic", "Refractory"]:
                add(
                    site + "_" + label,
                    "08.01",
                    site.lower() + " neutrophils",
                    sitegroup(label + " Periodontits"),
                    sitegroup("Control"),
                    label + " periodontitis",
                    note="shared controls within source; isolated neutrophils; no cross-site pooling",
                )
    elif g == 6751:
        for t in ["3", "4"]:
            add(
                "visit" + t + "_vs_pre",
                "08.01",
                "blood monocytes",
                within(lambda x: x["title"].endswith(" " + t)),
                within(lambda x: x["title"].endswith(" 1")),
                "visit " + t,
                "one week before treatment",
                lambda x: x["title"].split(",")[0],
                note="same people at two follow-ups; no parallel control",
            )
    elif g == 33774:
        for label, disease in [("Parodontitis", "08.01"), ("periimplantitis", "08.03")]:
            add(
                label,
                disease,
                "gingiva",
                within(lambda x: label in x["source_name"]),
                within(lambda x: "healthy individual" in x["source_name"]),
                label,
                note="shared controls; grouped using GEO source_name, not PI title; source RMA but linear values",
            )
    elif g == 52130:
        add(
            "oral_OLP",
            "08.04",
            "oral epithelium",
            start("oral lichen"),
            start("control oral"),
            "OLP",
            note="genital epithelium excluded",
        )
    elif g == 37265:
        add(
            "ulcer_paired",
            "08.05",
            "oral mucosa",
            dx("Ulcer"),
            dx("Normal"),
            "ulcer",
            "unaffected site",
            lambda x: x["a"]["patient"],
        )
        add(
            "ulcer_controls",
            "08.05",
            "oral mucosa",
            dx("Ulcer"),
            dx("Control"),
            "ulcer",
            note="same ulcers as paired analysis",
        )
    elif g == 36700:
        for label, disease in [
            ("Rheumatoid arthritis", "01.01"),
            ("Systemic lupus erythematosus", "01.02"),
        ]:
            add(
                label.split()[0] + "_vs_OA",
                disease,
                "synovium",
                dx(label),
                dx("Osteoarthritis"),
                label,
                "OA",
                role="disease_comparator",
                note="shared OA samples; age imbalance",
            )
    elif g == 153015:
        add(
            "RA_site",
            "01.01",
            "synovium",
            within(lambda x: x["title"].endswith("_SJ")),
            within(lambda x: x["title"].startswith("RA") and x["title"].endswith("_LJ")),
            "RA small joint",
            "RA large joint",
            lambda x: x["title"].split("_")[0],
            note="source-normalized intensities",
        )
        add(
            "RA_OA_large",
            "01.01",
            "synovium",
            within(lambda x: x["title"].startswith("RA") and x["title"].endswith("_LJ")),
            start("OA"),
            "RA large joint",
            "OA large joint",
            role="disease_comparator",
            note="large joints only; source-normalized intensities",
        )
    elif g == 102133:
        add(
            "new_CD",
            "02.01",
            "ileum",
            start("new_CD"),
            start("control_"),
            "new CD",
            note="new_CD titles only; other strata excluded",
        )
    elif g == 112366:
        v = lambda x: x["a"]["visit"]
        arm = lambda x: x["a"]["treatment_induction"]
        add(
            "baseline_CD",
            "02.01",
            "ileum",
            within(lambda x: v(x) == "I-WK0"),
            within(lambda x: v(x) == "Normal"),
            "CD induction baseline",
            "non-IBD",
            unit="subject",
            note="all induction arms before therapy; includes colon-only patients",
        )
        for k in ["Ust", "Pbo"]:
            add(
                k + "_week8",
                "02.01",
                "ileum",
                within(lambda x: v(x) == "I-WK8" and arm(x) == k),
                within(lambda x: v(x) == "I-WK0" and arm(x) == k),
                k + " week 8",
                k + " week 0",
                lambda x: x["a"]["subject"],
                note="within arm only; not a between-arm effect",
            )
    elif g == 14580:
        add("UC_pre", "02.02", "colon", dx("UC"), dx("Control"), "UC before infliximab")
    elif g == 22619:
        add(
            "UC_twins",
            "02.02",
            "colon",
            start("Diseased"),
            start("Healthy"),
            "UC twin",
            "healthy co-twin",
            lambda x: x["a"]["twin pair"],
            unit="twin_pair",
            note="different subjects matched by twin pair",
        )
    elif g == 37283:
        add(
            "UC_quiescent",
            "02.02",
            "colon",
            start("quiescent"),
            start("normal control"),
            "quiescent UC",
            note="excluded neoplasia",
        )
    elif g == 47908:
        add(
            "UC_nondysplastic",
            "02.02",
            "colon",
            dx("left-sided coltis") + dx("pancolitis"),
            dx("control"),
            "UC",
            note="left colon only, dysplasia excluded",
        )
    elif g == 48958:
        for st in ("active", "inactive"):
            add(
                "UC_" + st,
                "02.02",
                "colon",
                start("UC_" + st),
                dx("control"),
                "UC " + st,
                note="shared controls; possible source overlap with GSE75214",
            )
    elif g == 75214:
        for tag, disease, site in [
            ("UC", "02.02", "colon"),
            ("CD", "02.01", "colon"),
            ("CD", "02.01", "ileum"),
        ]:
            for st in ["active"] if tag == "CD" and site == "colon" else ["active", "inactive"]:
                key = "_".join([tag, site, st])
                add(
                    key,
                    disease,
                    site,
                    start(key),
                    within(lambda x: x["tissue"] == site and x["disease_raw"] == "control"),
                    tag + " " + st,
                    note="shared controls by site; same block as GSE59071; possible overlap with other GPL6244 series",
                )
    elif g == 14905:
        add(
            "PSO_LS",
            "06.01",
            "skin",
            start("Lesion Skin"),
            start("Normal Skin"),
            "psoriasis lesion",
        )
    elif g == 182740:
        for d, code in [("Psoriasis", "06.01"), ("Atopic_dermatitis", "06.02")]:
            add(
                d + "_LS",
                code,
                "skin",
                within(lambda x: x["title"].endswith("_LS") and x["disease_raw"] == d),
                dx("Normal_skin"),
                d + " lesion",
                note="shared normal controls; mixed diagnosis excluded",
            )
    elif g == 78097:
        add(
            "PSO_skin",
            "06.01",
            "skin",
            dx("Mild psoriasis skin") + dx("Severe psoriasis skin"),
            dx("Normal skin"),
            "psoriasis",
            note="pre-treatment, both severity strata",
        )
    elif g == 120721:
        for t in ["epidermis", "dermis", "whole_tissue"]:
            group = lambda label: within(
                lambda x: x["a"]["region"] == t and x["a"]["tissue"] == label
            )
            add(
                "AD_" + t,
                "06.02",
                "skin " + t,
                group("LS"),
                group("NL"),
                "AD lesion",
                "AD nonlesional",
                lambda x: x["a"]["patient id"],
                note="same patients across regions; normal controls have a different processing label",
            )
    elif g == 60709:
        add(
            "AD_LS",
            "06.02",
            "skin",
            start("lesional_skin_case"),
            start("non-lesional_skin_control"),
            "AD lesion",
            adj="sex",
            note="one matrix column per selected subject",
        )
    elif g == 30999:
        add(
            "PSO_pair",
            "06.01",
            "skin",
            within(lambda x: x["title"].endswith("_LS")),
            within(lambda x: x["title"].endswith("_NL")),
            "psoriasis lesion",
            "nonlesional",
            lambda x: x["a"]["subject"],
        )
    elif g == 53795:
        add(
            "acne_pair",
            "06.04",
            "skin",
            start("Acne lesion"),
            start("Acne non lesional"),
            "acne lesion",
            "nonlesional",
            lambda x: x["a"]["patient id#"],
        )
    elif g == 6475:
        add(
            "acne_pair",
            "06.04",
            "skin",
            within(lambda x: "Acne Lesion" in x["title"]),
            within(lambda x: "non-acne" not in x["title"] and "Normal Skin" in x["title"]),
            "acne lesion",
            "nonlesional",
            lambda x: x["title"].split()[0],
            note="excluded unrelated non-acne controls",
        )
    elif g == 128637:
        add(
            "HS",
            "06.06",
            "skin",
            dx("Hidradenitis suppurativa"),
            dx("Normal"),
            "hidradenitis suppurativa",
        )
    elif g == 37768:
        add(
            "COPD_smokers",
            "03.02",
            "lung",
            dx("moderate COPD"),
            dx("healthy smoker"),
            "moderate COPD",
            "healthy smoker",
            note="excluded non-smokers",
        )
    elif g == 76925:
        add(
            "COPD_lung",
            "03.02",
            "lung",
            start("case"),
            start("cont"),
            "COPD",
            "control",
            adj="age+sex+packyears",
        )
    elif g == 8581:
        add(
            "COPD_lung",
            "03.02",
            "lung",
            within(lambda x: re.fullmatch("Human_COPD_Case[0-9]+", x["title"])),
            within(lambda x: re.fullmatch("Human_Control[0-9]+", x["title"])),
            "COPD",
            "control",
            note="numbered titles only; excluded unclassified, 4a and X",
        )
    elif g == 29133:
        add(
            "ATII",
            "03.02",
            "lung ATII",
            dx("COPD"),
            dx("non-COPD"),
            "COPD",
            "non-COPD",
            note="isolated alveolar type II cells",
        )
    elif g == 56341:
        add(
            "COPD_airway",
            "03.02",
            "small airway",
            start("small_airway_bronch_COPD"),
            start("small_airway_bronch_NORMAL"),
            "COPD",
            "control",
            adj="age+sex+packyears",
        )
    elif g == 43523:
        add(
            "rhinitis",
            "03.05",
            "nasal epithelial cells",
            start("seasonal allergic rhinitis"),
            start("non-allergic control"),
            "seasonal allergic rhinitis",
            "non-allergic",
        )
    elif g == 10406:
        # Repeat the original probe completeness check on the staged GEO matrix.
        with gzip.open(work / f"{g}.gz", "rt") as matrix:
            for line in matrix:
                if line.startswith("!series_matrix_table_begin"):
                    break
            probe_rows = csv.reader(matrix, delimiter="\t")
            ids = next(probe_rows)[1:]
            missing = collections.Counter()
            total = 0
            for row in probe_rows:
                if row[0] == "!series_matrix_table_end":
                    break
                total += 1
                missing.update(k for k, v in zip(ids, row[1:], strict=True) if not v)
            excluded = {k for k, n in missing.items() if n > total * 0.10}
            assert (
                total
                and len(excluded) == 1
                and excluded.issubset({x["sample_id"] for x in dx("CRS")})
            )
        for k, d in [("CRS", "03.06"), ("CF", "03.04")]:
            add(
                k,
                d,
                "sinus mucosa",
                [x for x in dx(k) if x["sample_id"] not in excluded],
                dx("normal"),
                k,
                note="shared controls; CF includes concomitant CRS; excluded CRS sample missing >10% probes",
            )
    elif g == 243173:
        add(
            "PD_cautious",
            "08.01",
            "gingiva",
            within(lambda x: x["title"].startswith("Perio") and x["key"].startswith("perio")),
            start("Healthy"),
            "chronic periodontitis",
            role="sensitivity",
            note="only matching Perio labels vs healthy HV samples; exclude ambiguous HV/D labels, LAD1; human ENSG, conflicting mouse mapping text",
        )
    elif g == 351251:
        add(
            "PD",
            "08.01",
            "subgingival periodontal tissue",
            dx("periodontitis"),
            dx("periodontally healthy"),
            "periodontitis",
            unit="subject",
            note="one person per library per source; labels matched by Sample_description not column order",
        )
    elif g == 198359:
        add(
            "pulpitis",
            "08.09",
            "dental pulp",
            dx("pulpitis"),
            dx("normal"),
            "pulpitis",
            note="excluded caries",
        )
    elif g == 285865:
        for k in ["trauma", "osteoarthritis"]:
            add(
                "RA_" + k,
                "01.01",
                "synovium",
                dx("rheumatoid arthritis"),
                dx(k),
                "RA",
                k,
                role="disease_comparator",
                note="same cases; trauma is not healthy",
            )
    elif g == 311923:
        add(
            "RA",
            "01.01",
            "synovium",
            dx("Rheumatoid arthritis"),
            dx("healthy volunteer"),
            "RA",
            role="ra_external",
            note="library names from Sample_description; three samples each",
        )
    elif g == 199152:
        for k, d in [("RA-UIP", "01.01"), ("IPF_UIP", "03.03")]:
            add(
                k,
                d,
                "lung",
                dx(k),
                dx("CTL"),
                k,
                "non-UIP",
                note="shared controls, lung UIP, not a synovial comparison",
            )
    elif g == 121212:
        for k, d in [("PSO", "06.01"), ("AD", "06.02")]:
            ls = within(
                lambda x: x["title"].startswith(k + "_")
                and x["a"]["skin type"] in ("lesional", "chronic_lesion")
            )
            nl = within(
                lambda x: x["title"].startswith(k + "_") and x["a"]["skin type"] == "non-lesional"
            )
            add(
                k + "_LS",
                d,
                "skin",
                ls,
                start("CTRL_"),
                k + " lesion",
                note="shared controls; includes chronic AD lesion",
            )
            add(
                k + "_pair",
                d,
                "skin",
                ls,
                nl,
                k + " lesion",
                "nonlesional",
                lambda x: x["title"].split("_")[1],
                note="within diagnosis donor code",
            )
    else:
        raise ValueError(g)
write("design.tsv", jobs)
write(work / "samples.tsv", members)
