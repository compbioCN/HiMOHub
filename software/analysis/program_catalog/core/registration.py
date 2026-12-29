from info import *
import json

assays = [
    "sc/snRNA",
    "Bulk RNA",
    "Microarray",
    "Small RNA",
    "Other ncRNA",
    "Targeted RNA",
    "Spatial RNA",
    "Spatial protein",
    "Histology",
    "Protein panel",
    "Proteomics",
    "CITE / AbSeq",
    "Flow",
    "CyTOF",
    "TCR / BCR",
    "DNA methylation",
    "ATAC",
    "ChIP",
    "GWAS",
    "eQTL",
    "pQTL",
    "Metabolomics",
    "Lipidomics",
    "16S",
    "HOMIM",
]
families = [
    "sc/snRNA",
    "Bulk RNA",
    "Array",
    "Small RNA",
    "Other RNA",
    "Targeted",
    "Spatial",
    "Spatial",
    "Pathology",
    "Protein",
    "Protein",
    "CITE",
    "Flow",
    "Flow",
    "TCR/BCR",
    "DNAme",
    "ATAC",
    "ChIP",
    "GWAS",
    "QTL",
    "QTL",
    "Metab.",
    "Lipids",
    "Microbes",
    "Microbes",
]
systems = [
    "Rheumatic",
    "Digestive",
    "Respiratory",
    "Nervous",
    "Cardiometabolic",
    "Skin",
    "Urogenital",
    "Oral",
    "Systemic",
]


def register():
    r = read(D / "registry.tsv")
    assert len(r) == 3151 and r.assay.nunique() == len(assays)
    m = dict(zip(r.assay.unique(), assays))
    r["family"] = r.assay.map(dict(zip(m, families)))
    r["assay"] = r.assay.map(m)
    r["codes"] = r.disease_id.str.split(" / ")
    r["idx"] = np.arange(len(r))
    r["status"] = (
        r.status.replace(
            {
                "已入命名图谱": "Named atlas",
                "已有历史比较": "Prior comparison",
                "新增独立任务": "New analysis",
                "有候选窗口": "Candidate contrast",
                "无可用窗口": "No contrast",
                "已改派至 bulk RNA": "Bulk RNA",
                "早期记录 review": "In review",
                "合并至唇腺空间研究": "Pooled spatial study",
                "平台改派至芯片": "Microarray",
                "按脂质组分析": "Lipidomics",
                "作者汇总已索引": "Author summaries",
                "同条码初筛": "Shared barcodes",
            }
        )
        .str.replace("早期记录 ", "")
        .str.replace("_", " ")
    )
    d = read(D / "diseases.tsv")
    d["group"] = d.disease_id.str[:2].astype(int) - 1
    rx = r.explode("codes")
    assert set(rx.codes) <= set(d.disease_id)
    u = rx.assign(system=rx.codes.str[:2].astype(int).map(dict(enumerate(systems, 1))))
    cov = (
        u.groupby(["system", "family"])
        .idx.nunique()
        .unstack()
        .reindex(index=systems, columns=list(dict.fromkeys(families)))
        .fillna(0)
        .astype(int)
    )
    save(cov.reset_index(), "coverage12.tsv")
    d["entries"] = d.disease_id.map(rx.groupby("codes").idx.nunique()).fillna(0).astype(int)
    d["included"] = (
        d.disease_id.map(rx[rx.status == "Named atlas"].groupby("codes").project.nunique())
        .fillna(0)
        .astype(int)
    )
    obj = dict(
        systems=systems,
        assays=assays,
        labels=m,
        codes=d[["group", "disease_id", "label", "entries", "included", "disease"]].to_dict(
            "records"
        ),
        rows=r[["idx", "project", "assay", "family", "codes", "status", "title", "url"]].to_dict(
            "records"
        ),
    )
    (R / "portal/explorer/registry.json").write_text(json.dumps(obj, ensure_ascii=False))
    print(r.project.nunique(), cov.values.sum(), cov.values.max(), d.entries.sum())


if __name__ == "__main__":
    register()
