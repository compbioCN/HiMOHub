from common import *

levels = {
    "sample_screen": "PD_HOMIM_plaque",
    "sensitivity": "RA_16S_Beijing",
    "treated_ex_vivo": "BW_148403_JQ1 BW_148403_JQ1_IL1b BW_183257_CD4",
    "alternative_comparator": "scATAC_280714_CD4",
    "mixed_phenotype": "BW_255396_mono",
    "sample_code_no_subject_map": "RA_16S_shared",
    "source_processing_differs": "VDJ_308513_SS VDJ_308513_RA",
    "within_subject": "SLE_TCR_D28 SLE_TCR_M3 MASH_16S_w12 MASH_16S_w24 PD_HOMIM_paired",
}
for p in (H / "input").glob("*/model.tsv"):
    (m,) = read(p)
    job = m["job"]
    m["tier"] = next((k for k, v in levels.items() if job in v.split()), "within_study")
    if job.startswith("scATAC_243917"):
        m["tier"] = "within_disease"
    if job == "BW_183257_CD4":
        m["tissue"] = "stimulated CD4 T cells"
    if job.startswith("scATAC_280714"):
        m["note"] = (
            "Exploratory, colorectal cancer comparators. Only one peak per promoter per sample retained, peak boundaries vary across samples."
        )
    save(p, [m])
