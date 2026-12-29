from base import *

defs = {
    "SS_gland": (
        "mixed_symptomatic",
        "正常标注含症状对照",
        "disease=normal, medical_background includes dry eye or xerostomia",
        "14名参照中9名有眼干或口干，未核实其余人全身健康",
    ),
    "AD_skin": (
        "explicit_healthy",
        "健康皮肤",
        "normal / disease_lesional=Healthy",
        "病灶对健康，不含同病非病灶",
    ),
    "JDM_blood": (
        "explicit_healthy",
        "健康对照",
        "normal / case_control=HC at V1",
        "首访病例含治疗及不同活动度",
    ),
    "CF_lavage": (
        "explicit_healthy",
        "健康标注对照",
        "normal / NON_CF.CTRL / treatment=healthy",
        "病例 untreated，参照健康标注未排除其他疾病",
    ),
    "MAFLD_WBC": (
        "explicit_healthy",
        "健康对照",
        "Control / condition=0_healthy",
        "病例含不同程度",
    ),
    "IPF_lung_geo": ("source_control", "来源标注对照", "disease=Control", "未据此推断供者健康"),
    "CD_ibdverse": (
        "source_normal",
        "正常标注且无炎症",
        "disease=normal / author_inflammation_status=uninflamed",
        "全组织未见同一供者带 CD 诊断标签。病例复用于 CD_activity",
    ),
    "CD_ileum": (
        "explicit_healthy",
        "健康对照",
        "normal / disease_status=Healthy / uninflamed",
        "病例包括炎症和非炎症取材",
    ),
    "CD_activity": (
        "within_disease",
        "克罗恩病非炎症组织",
        "Crohn disease / author_inflammation_status=uninflamed",
        "与 CD_ibdverse 复用病例，非健康对照",
    ),
    "COPD_lung": (
        "surgical_tissue",
        "外科切除正常组织",
        "normal / sampled_site_condition=healthy / surgical resection",
        "仅反映组织状态",
    ),
    "RA_blood": (
        "source_normal",
        "来源标注正常",
        "normal / activity_python_crp=control",
        "病例7名有 MTX 标注，2名缓解",
    ),
    "SLE_blood": (
        "source_normal",
        "来源标注正常",
        "normal / Processing_Cohort=2",
        "病例均为 managed",
    ),
    "PD_gum": (
        "source_normal",
        "来源标注正常",
        "normal / GSE164241 + GSE152042",
        "合并两个研究，不能视作两个独立验证",
    ),
}
src = {(r["contrast"], r["donor"]): r for r in rd("source_units.tsv.gz")}
scores = {(r["model"], r["donor"]): r for r in rd(U / "cells/donor_scores.tsv.gz")}
studies = []
for names, pfx in [(M, "sc_"), (D, "sc_secondary_")]:
    models = []
    units = []
    for j in dict.fromkeys(r["contrast"] for r in names):
        qc = {r["donor"]: r for r in rd(path(j) / "qc.tsv") if int(r["kept"]) >= 100}
        ps = [
            x
            for x in rd(path(j) / "pseudobulk.tsv")
            if x["donor"] in qc and int(x["cells"]) >= 20 and int(x["umi"]) >= 10000
        ]
        cat, lab, ev, ca = defs[j]
        desc = dict(reference_class=cat, reference_label=lab, evidence=ev, caveat=ca)
        jobs = [v for v in names if v["contrast"] == j]
        study = {
            k: jobs[0][k]
            for k in ["contrast", "project", "disease_id", "tissue", "main", "file_id"]
        }
        study.update(desc, n_models=len(jobs))
        for v in jobs:
            model = {
                k: v[k]
                for k in [
                    "id",
                    "contrast",
                    "project",
                    "disease_id",
                    "lineage",
                    "n1",
                    "n0",
                    "cells1",
                    "cells0",
                    "tissue",
                    "main",
                    "fraction_n1",
                    "fraction_n0",
                ]
            }
            model.update(desc)
            for i, arm in [("1", "case"), ("0", "control")]:
                rows = [x for x in ps if x["lineage"] == v["lineage"] and x["arm"] == arm]
                assert len(rows) == int(v["n" + i]) and sum(int(x["cells"]) for x in rows) == int(
                    v["cells" + i]
                ), (j, v["lineage"], len(rows), v["n" + i])
                model["female" + i] = sum(x["sex"] == "female" for x in rows)
                model["unknown_sex" + i] = sum(x["sex"] not in ("female", "male") for x in rows)
                for x in rows:
                    h = x["donor"]
                    s = src[j, h]
                    assert s["arm"] == arm
                    y = dict(
                        id=v["id"],
                        contrast=j,
                        donor=h,
                        arm=arm,
                        cells=x["cells"],
                        retained=qc[h]["kept"],
                        umi=x["umi"],
                        reference_class=cat,
                        lineage=x["lineage"],
                        disease=s["disease"],
                        clinical=s["clinical"],
                    )
                    if names is M:
                        chk = scores.pop((v["id"], h))
                        assert all(y[k] == chk[k] for k in ["arm", "cells", "retained", "umi"])
                    units.append(y)
            models.append(model)
        for i, arm in [("1", "case"), ("0", "control")]:
            z = [x for x in units if x["contrast"] == j and x["arm"] == arm]
            study["qc_n" + i] = sum(x["arm"] == arm for x in qc.values())
            study["union_n" + i] = len(set(x["donor"] for x in z))
            study["cells" + i] = sum(int(x["cells"]) for x in z)
        studies.append(study)
    save(pfx + "models.tsv", models)
    save(pfx + "units.tsv.gz", units)
assert not scores
save("sc_studies.tsv", studies)
