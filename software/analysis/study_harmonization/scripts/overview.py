from base import *
from collections import Counter, defaultdict


def coverage(c):
    projects = list(rows(T / "project_qc.tsv"))
    assert len(projects) == 3142
    bulk = {r["project"]: r for r in rows("bulk/registry.tsv")}
    multi = defaultdict(list)
    for t in rows("multi/inventory.tsv"):
        multi[t["project"]].append(t)
    mat = defaultdict(list)
    for t in rows(T / "manifest.tsv"):
        if t["modality"] == "DNA 甲基化":
            for k in t["projects"].split("|"):
                mat[k].append(t)
    cms = Counter("GEO/" + x["project"] for x in rows("methyl/summary.tsv"))
    hold = {x["project"]: x for x in rows("geo/registry.tsv")}
    add = (
        {x["project"]: x for x in rows("extra/registry.tsv")}
        if Path("extra/registry.tsv").exists()
        else {}
    )
    files = {x["file_id"]: x for x in rows(A / "inventory/h5ad_check.tsv")}
    hdone = {
        x["tag"]: x["source"]
        for f in [
            A / "analysis/summary.tsv",
            B / "analysis/summary.tsv",
            "geo/analysis/summary.tsv",
            "extra/analysis/summary.tsv",
        ]
        for x in rows(f)
    }
    labels = defaultdict(set)
    used = defaultdict(set)
    nums = Counter()
    sproj = Counter()
    for x in c.execute("select * from comparison"):
        p = x["project"]
        labels[p].update(x["disease_id"].split("|"))
        used[p].add(x["modality"])
        nums[p] += 1
        if x["category"] == "single":
            sproj[p] += 1
    nogwas = {
        "GWAS Catalog/" + r["project"] for r in c.execute("select * from traits where usable=0")
    }
    lung = {
        r[0]
        for r in c.execute(
            "select distinct project from comparison where contrast in ('Emp_immune','Emp_nonimmune','Emphysema_lung')"
        )
    }

    def stat(v):
        p = v["project"]
        obs = []
        why = []
        category = "not_modeled"
        if p in bulk:
            obs.append("bulk")
            why.append(bulk[p]["reason"])
        if p in multi:
            obs.append("multi")
            why.extend(x["reason"] for x in multi[p])
        if p in mat:
            obs.append("methyl")
            if not cms[p]:
                why.append(
                    "twin pairs insufficient residual df"
                    if p == "GEO/GSE32148"
                    else "no conventional series matrix matched"
                    if not any(x["role"] == "series_matrix" for x in mat[p])
                    else "no audited CpG design for this analysis"
                )
        if p in hold:
            obs.append("geo")
            why.append(review.get(p, hold[p]["reason"]))
        if p in add:
            obs.append("extra")
            why.append(review.get(p, add[p].get("reason", "")))
        if p in hnote:
            obs.append("H5AD")
            why.extend(sorted(hnote[p]))
        if p.startswith("GWAS Catalog/"):
            category = "locus_screen"
            why.append(
                "No comparable harmonized coordinates. Do not interpret as negative."
                if p in nogwas
                else "107 gene windows, study-level summary statistics"
            )
        if p in lung:
            why.append("Emphysema releases share 54082 cells. Count only once.")
        if p == "ArrayExpress/E-MTAB-14039":
            why.append("Primary screen excluded two archives that failed CRC, see repair audit")
        if "pQTL" in v["modalities"]:
            category = "protein_QTL_summary"
            why.append("source cis pQTL table")
        if p == "专题资源/IBDverse":
            category = "colocalization"
            why.append(
                "complete colocalization and clump summaries, full eQTL archives incomplete at intake"
            )
        if p in ("ArrayExpress/E-MTAB-16999", "ArrayExpress/E-MTAB-16986"):
            category = "overlap_reanalysis"
        if used[p]:
            category = "modeled"
        if not why:
            why = [
                "not part of a modeled contrast in the study atlas snapshot"
                if int(v["screened_results"] or 0)
                else "no usable result in registry screen"
            ]
        return dict(
            project=p,
            disease_id="|".join(sorted((set(v["disease_ids"].split("|")) | labels[p]) - {""})),
            registered_ids=v["disease_ids"],
            model_ids="|".join(sorted(labels[p])),
            modality=v["modalities"],
            status=category,
            keys=nums[p],
            modeled="|".join(sorted(used[p])),
            details="|".join(obs),
            reason=" / ".join(dict.fromkeys(x for x in why if x)),
            overlap_group=v["block_id"],
            title=v["title"],
            url=v["study_url"],
        )

    notes = {
        "3fbcec": "overlapping bronchus release",
        "57ef2a": "integrated lung atlas, overlap with component studies unresolved",
        "858651": "no CD among primary rows",
        "6d5e9e": "secondary to GSE118257, tissue mismatch",
        "bf1c84": "likely CD_child reuse",
        "b151d6": "at most two controls per segment",
        "a7bbd6": "two cases and one passing control",
        "185526": "no healthy comparator",
        "dfef7c": "no matched respiratory comparison",
        "ab2673": "non-comparable brain regions",
        "e82072": "cancer source not matched",
        "94c01a": "Discovery and Replication stratified, same IBDverse subjects",
        "5f1c37": "IBDverse sample reuse, tissue counts only",
        "2c0b57": "matrix and registration disagree",
    }
    for tags, desc in [
        ("216875 64e6df ef30c2", "multi-diagnosis or low number per clean arm"),
        ("afdaba cf80b7 ecd1ef", "low per-segment cases and reused sorting fractions"),
        ("ab138f dd71cc", "two primary PBC donors, no matched normal"),
        ("00462d 8f24e0 ae4630 d3c8d7", "cultured airway subset, time or control issues"),
    ]:
        notes.update({t: desc for t in tags.split()})
    review = (
        {x["project"]: x["note"] for x in rows("inventory/h5review.tsv")}
        if Path("inventory/h5review.tsv").is_file()
        else {}
    )
    hnew = []
    hnote = defaultdict(set)
    for old in rows(B / "inventory/h5ad_review.tsv"):
        k = old["file_id"]
        t = k[:6]
        p = old["project"]
        x = files.get(k, {})
        reason = notes.get(t, "")
        if not reason:
            if t in hdone:
                reason = "previously included"
            elif old["primary_rows"] == "0":
                reason = "no primary cells"
            elif p in review:
                reason = review[p]
            elif p in hold:
                reason = hold[p]["reason"]
            elif p in add:
                reason = add[p].get("reason", "")
            else:
                reason = "requires phenotype and count-layer review"
        hnote[p].add(reason)
        hnew.append(
            dict(
                file_id=k,
                project=p,
                filename=old["filename"],
                prior_model=old["previous"] or old["current"],
                scale=x.get("scale_review", ""),
                stage3_disposition=reason,
            )
        )
    assert len(hnew) == 144
    write("inventory/h5ad.tsv", hnew)
    reg = list(map(stat, projects))
    write("inventory/project.tsv", reg)
    dx = []
    for a in rows(T / "diseases.tsv"):
        g = a["disease_id"]
        p = [t for t in reg if g in t["registered_ids"].split("|")]
        mods = [x for x in c.execute("select *from comparison") if g in x["disease_id"].split("|")]
        dx.append(
            dict(
                disease_id=g,
                system=a["system"],
                disease=a["disease"],
                registered=len(p),
                projects=len({x["project"] for x in mods}),
                comparisons=len(mods),
                sc_sources=len({x["project"] for x in mods if x["category"] == "single"}),
                bulk_sources=len(
                    {x["project"] for x in mods if x["modality"] in ("array", "bulk_RNA")}
                ),
                methyl_sources=len(
                    {x["project"] for x in mods if x["modality"] == "DNA_methylation"}
                ),
                gwas_sources=sum(x["status"] == "locus_screen" for x in p),
                modalities="|".join(sorted({x["modality"] for x in mods})),
            )
        )
    write("inventory/disease.tsv", dx)
    print(
        "projects",
        len(reg),
        Counter(x["status"] for x in reg),
        "dx",
        len(dx),
        sum(x["projects"] > 0 for x in dx),
        flush=True,
    )
