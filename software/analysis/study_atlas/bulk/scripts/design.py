from common import *
import json, re

manifest = read("staged.tsv")
jobs = []
splits = []
# Same discovery score, fixed members and signs. Only within-study estimates.
linear = {55235, 55457, 55584, 21942, 26484, 56649, 113469, 166388}
adj = {
    55457,
    55584,
    209567,
    113469,
    137340,
    143303,
    147880,
    212331,
    185263,
    114669,
    154926,
    19187,
    130955,
    73754,
    93272,
}
studies = {int(d["project"][7:]): d for d in manifest}
for g, design in studies.items():
    if g in (125818, 147878):
        continue
    rs = samples(g)
    fn = design["filename"]
    tech = "array" if "series_matrix" in fn else ("RSEM" if g in (97165, 89408) else "counts")
    hdr = (Path("work") / f"{g}.cols").read_text().splitlines()
    prof = {}
    for x in rs:
        x["a"] = dict(i.split(": ", 1) for i in json.loads(x["characteristics_json"]) if ": " in i)
        t = x["title"]
        if g == 89408:
            key = t.replace("healthy tissue ", "normal_tissue_").replace(
                "rheumatoid arthritis tissue ", "RA_tissue_"
            )
        elif g == 97165:
            key = re.search(r"\((RA_(post|pre)_\d+)\)", t)[1]
        elif g in (303468, 154926, 123496, 185263):
            key = t
        else:
            key = x["sample_id"]
        x["key"] = key

    def add(
        tag,
        subset,
        dx,
        tissue,
        case="case",
        ref="healthy",
        adjust=None,
        role="tissue_check",
        note="",
    ):
        subset = [x for x in subset if x.get("label")]
        count = collections.Counter(x["label"] for x in subset)
        assert count["case"] >= 3 and count["control"] >= 3, (g, tag, count)
        tag = "GSE" + str(g) + "__" + tag
        assert len(set(x["platform"] for x in subset)) == 1
        assert all(x["organism"] == "Homo sapiens" for x in subset)
        pl = subset[0]["platform"]
        unit = "sample" if g != 97165 else "paired_person"
        if adjust is None:
            adjust = "age+sex" if g in adj else "sex" if g == 89408 else ""
        if g in (113469, 154926):
            adjust = "age"
        if g == 185263:
            adjust = "age+sex+center"
        if g == 97165:
            adjust = "pair"
        block = cols("select block_id from split_guard where project=?", design["project"])[0]
        if g in (55235, 55457, 55584, 12021):
            block = "RA_24690414"
        if g in (89408, 97165):
            block = "RA_89408_97165"
        if g in (143303, 147878, 147880):
            block = "Airway_Newcastle"
        if g in (153739, 153740):
            block = "Endometrium_153739_40"
        info = dict(
            contrast=tag,
            project=design["project"],
            disease_id=dx,
            tissue=tissue,
            role=role,
            block_id=block,
            group1=case,
            group0=ref,
            n1=count["case"],
            n0=count["control"],
            unit=unit,
            platform=pl,
            assay=tech,
            transform="log2(x+1)"
            if g in linear
            else ("source_log" if tech == "array" else "voom_TMM"),
            covariates=adjust or "none",
            notes=note,
            file_id=design["file_id"],
        )
        assert len(set(x["key"] for x in subset)) == len(subset)
        assert len(set(x["sample_id"] for x in subset)) == len(subset)
        if g != 97165 and all(x["donor_id"] for x in subset):
            assert len(set(x["donor_id"] for x in subset)) == len(subset)
        for x in subset:
            assert hdr.count(x["key"]) == 1, (g, x["key"])
            age = x["age_raw"] or ""
            sex = x["sex"] or ""
            if g == 73754:
                age = x["a"]["age (yr)"]
                sex = x["a"]["Sex"][0]
            if g == 130955:
                sex = {"0": "F", "1": "M"}[x["a"]["sex (0 = female, 1 = male)"]]
            if g == 19187:
                age = age.split()[0]
            if "age" in adjust:
                assert 0 < float(age) < 110, (g, age)
            if "sex" in adjust:
                assert sex in ("F", "M"), (g, sex)
            splits.append(
                dict(
                    contrast=tag,
                    sample_id=x["sample_id"],
                    arm=x["label"],
                    col=hdr.index(x["key"]) + 1,
                    age=age if "age" in adjust else "",
                    sex=sex if "sex" in adjust else "",
                    center=x["a"].get("collection location", "") if "center" in adjust else "",
                    pair=x["donor_id"] if g == 97165 else "",
                )
            )
        jobs.append(info)
        print(tag, dx, count, flush=True)

    for x in rs:
        x["label"] = {"case": "case", "healthy_label": "control"}.get(x["group_label"])
        if g == 89408:
            x["label"] = (
                "case"
                if x["group_label"] == "case"
                else ("control" if x["disease_raw"] == "Normal" else None)
            )
        if g in (55457, 55584):
            x["label"] = {"Rheumatoid arthritis": "case", "Normal": "control"}.get(
                x["title"].split(",")[0]
            )
        if g == 97165:
            x["label"] = {"Baseline": "control", "6 mo tDMARD": "case"}[x["time_raw"]]
    if g in (55235, 55457, 55584, 89408):
        if g != 55584:
            add(
                "ra_healthy",
                rs,
                "01.01",
                "synovium",
                "RA",
                "healthy",
                role="ra_external",
                note="source-level replication; same publication across GPL96 centers"
                if g != 89408
                else "normal and RA title numbers matched within phenotype; early and established combined",
            )
        if g == 89408:
            add(
                "ra_adult_age",
                [x for x in rs if x["age_raw"] not in ("NA", None) and float(x["age_raw"]) >= 18],
                "01.01",
                "synovium",
                "RA",
                "healthy",
                "age+sex",
                "sensitivity",
                "complete age >=18",
            )
        rr = [
            x
            for x in rs
            if x["label"] == "case"
            or (
                x["title"]
                .lower()
                .startswith(("osteoarthritis", "synovial tissue from osteoarthritic"))
            )
        ]
        for x in rr:
            if not x["label"]:
                x["label"] = "control"
            if g == 89408:
                x["key"] = (
                    x["title"]
                    .replace("osteoarthritis tissue ", "OA_tissue_")
                    .replace("rheumatoid arthritis tissue ", "RA_tissue_")
                )
        add("ra_oa", rr, "01.01", "synovium", "RA", "osteoarthritis", role="disease_comparator")
    elif g == 97165:
        assert len(set(x["donor_id"] for x in rs)) == 19
        add(
            "six_month_change",
            rs,
            "01.01",
            "synovium",
            "6 months tDMARD",
            "baseline",
            role="paired",
            note="19 pairs; potential baseline reuse in GSE89408",
        )
    elif g in [19187, 36807, 48280, 169568, 48634]:
        tissues = sorted(set(x["tissue_raw"] for x in rs)) if g == 48634 else ["all"]
        for tissue in tissues:
            for dx in sorted(
                set(x["disease_id"] for x in rs if x["disease_id"] and "|" not in x["disease_id"])
            ):
                use = [
                    x
                    for x in rs
                    if (x["disease_id"] == dx or x["label"] == "control")
                    and (g != 48634 or x["tissue_raw"] == tissue)
                ]
                t = tissue if g == 48634 else use[0]["tissue"]
                if g == 48634:
                    assert len(set(x["title"].split()[-1] for x in use)) == len(use)
                add(
                    t.replace(" ", "_") + "_" + dx.replace(".", ""),
                    use,
                    dx,
                    t,
                    note="shared references within accession, do not pool",
                )
    elif g == 123496:
        for t in sorted(set(x["tissue_raw"] for x in rs)):
            add(
                t.replace(" ", "_"),
                [x for x in rs if x["tissue_raw"] == t],
                "04.01",
                t,
                note="regions from same experiment; no pooling",
            )
    elif g == 200977:
        for typ in ["GPP", "PV"]:
            add(
                typ,
                [x for x in rs if x["title"].startswith(typ) or x["label"] == "control"],
                "06.01",
                "blood",
                case=typ,
                note="shared controls",
            )
    else:
        pick = {
            21942: lambda r: "technical replicate 2" not in r["title"],
            53431: lambda r: r["time_raw"] == "pre-UV",
            61635: lambda r: r["title"].endswith("V1"),
            93272: lambda r: r["title"].endswith("_1)") and r["a"]["batch"] == "1",
            137340: lambda r: r["title"].endswith("D1"),
            130955: lambda r: r["a"]["biopsy number for this subject"] == "1",
            117405: lambda r: r["disease_raw"] == "psoriasis" and r["platform"] == "GPL11154",
            185263: lambda r: r["a"]["collection location"]
            in ("australia", "colombia", "vancouver"),
        }
        filt = pick.get(g, lambda r: True)
        use = [
            x
            for x in rs
            if x["label"]
            and ((x["label"] == "control" and g not in (93272, 130955, 185263)) or filt(x))
        ]
        (dx,) = set(x["disease_id"] for x in use if x["label"] == "case")
        tissues = set(x["tissue"] for x in use)
        t = {
            56649: "CD4 T cells",
            47598: "activated T cells",
            173789: "CD19 B cells",
            186054: "neutrophils",
            117875: "ileal epithelial cells",
            199819: "PBMC",
            226933: "PBMC",
            166388: "epidermis",
            154926: "minor salivary gland",
        }.get(g, next(iter(tissues)))
        note = {
            21942: "technical replicate 1 only where repeated",
            53431: "pre UV only",
            61635: "V1 only",
            93272: "batch 1 visit suffix 1 only",
            137340: "day 1 only",
            130955: "first biopsy only",
            117405: "conventional psoriasis GPL11154 only",
            185263: "three centers with both groups only",
            173735: "human liver only",
            98422: "renal biopsy GPL11154 only",
            303468: "OLP only; excluded oral lichenoid lesions",
            166388: "reported scale mixed MAS5/RMA; values require log; exploratory",
            26484: "participants selected by Sema4A strata",
        }.get(g, "")
        add("case_healthy", use, dx, t, note=note)
write("design.tsv", jobs)
write("work/samples.tsv", splits)
