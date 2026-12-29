from hlib import *

mods = (
    "空间转录组",
    "DNA 甲基化",
    "靶向蛋白／抗体面板",
    "质谱蛋白组（含糖蛋白、宏蛋白）",
    "空间蛋白及免疫成像",
)
ps = list(
    rows(
        "select distinct project,modality from project_modalities where modality in (?,?,?,?,?) order by modality,project",
        *mods,
    )
)
pilot = ["GEO/GSE173081", "GEO/GSE206391", "Allen Institute/doi:10.1126/scitranslmed.adt7214#Olink"]
catalog = []
stats = collections.defaultdict(lambda: collections.Counter())
for p, m in ps:
    (pp,) = rows("select * from project_qc where project=?", p)
    labels = rows(
        "select distinct disease_id from project_modalities where project=? and modality=? order by disease_id",
        p,
        m,
    )
    assets = rows(
        "select distinct file_id,disposition,category from v_project_files where project=? and modality=?",
        p,
        m,
    )
    tiers = collections.Counter(
        t[0]
        for t in rows(
            "select distinct tier,file_id from assay_files where project=? and modality=?", p, m
        )
    )
    (coords,) = rows(
        "select count(distinct h.file_id) from h5_inventory h join v_project_files v on v.file_id=h.file_id where v.project=? and v.modality=? and h.spatial_coordinates=1",
        p,
        m,
    )[0]
    total = len(assets)
    scr = sum(z["disposition"] == "screened" for z in assets)
    state = (
        "quantified_subset"
        if p in pilot
        else ("no_screened_result" if not scr else "review_design")
    )
    catalog.append(
        [
            p,
            m,
            "|".join(z[0] for z in labels),
            total,
            scr,
            pp["gsm"],
            pp["donor_codes"],
            pp["block_id"],
            pp["block_projects"],
            coords,
            "|".join(f"{k}={n}" for k, n in sorted(tiers.items())),
            state,
            pp["review_flags"],
            pp["title"],
            pp["study_url"],
        ]
    )
    stats[m].update([state])
write(
    "inventory.tsv",
    "project modality disease_ids files screened geo_samples geo_donor_labels block_id block_projects h5_with_coordinates preview_tiers status review_flags title url",
    catalog,
)
print("total", len(ps), "distinct projects", len(set(x[0] for x in ps)))
for m in mods:
    print(m, sum(stats[m].values()), dict(stats[m]))
