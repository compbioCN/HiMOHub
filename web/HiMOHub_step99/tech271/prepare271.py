"""One evidence line per supported deposited matrix. Public metadata, never individual IDs.
Exact code/GPL keys are deliberate. No vocabulary classification by abstract or matrix size.
"""

from source_fields import *
from count_check import confirm

EVIDENCE = {
    "GSE11307": {
        "GPL6803": (
            "qpcr",
            "hyb_protocol",
            "TaqMan",
            "TaqMan RT-qPCR on a microfluidic card. The source reports normalization to 18S Ct.",
        )
    },
    "GSE132006": {
        "GPL19965": (
            "ncounter",
            "summary",
            "nCounter",
            "PanCancer Immune Profiling Panel. The same assay was used for whole blood and PBMCs.",
        )
    },
    "GSE144813": {
        "GPL28122": (
            "ncounter",
            "scan_protocol",
            "nCounter",
            "Expression quantified with the nCounter Digital Analyzer.",
        )
    },
    "GSE158326": {
        "GPL18649": ("ncounter", "summary", "nCounter", "nCounter assay with nSolver processing.")
    },
    "GSE176510": {
        "GPL28577": (
            "ncounter",
            "hyb_protocol",
            "nCounter",
            "Human Immunology Panel read on the nCounter Digital Analyzer.",
        )
    },
    "GSE200306": {
        "GPL21847": (
            "ncounter",
            "scan_protocol",
            "nCounter",
            "Direct transcript counts using the nCounter Digital Analyzer.",
        )
    },
    "GSE208220": {
        "GPL21847": (
            "ncounter",
            "scan_protocol",
            "nCounter",
            "Human Immunology v2 CodeSet. Both the scan and processing protocols identify nCounter.",
        )
    },
    "GSE214820": {
        "GPL31258": ("ncounter", "overall_design", "nCounter", "Human Fibrosis v2.0 Panel.")
    },
    "GSE229605": {
        "GPL33340": (
            "ncounter",
            "summary",
            "nanostring",
            "Custom NanoString panel. The GEO platform title explicitly identifies nCounter.",
        )
    },
    "GSE261305": {
        "GPL25507": (
            "ncounter",
            "data_processing",
            "nCounter",
            "NanoString immune profiling panel processed with nSolver.",
        )
    },
    "GSE270312": {
        "GPL34626": (
            "ncounter",
            "scan_protocol",
            "nCounter",
            "Measurement on the nCounter Digital Analyzer.",
        )
    },
    "GSE280220": {
        "GPL19963": (
            "ncounter",
            "extract_protocol_ch1",
            "nCounter",
            "Human Immunology v2 panel with custom probes. The deposited values are log2 transformed.",
        )
    },
    "GSE287880": {
        "GPL35323": ("ncounter", "hyb_protocol", "nCounter", "nCounter v3.0a miRNA assay.")
    },
    "GSE294059": {
        "GPL24676": (
            "rnaseq",
            "library_strategy",
            "RNA-Seq",
            "Illumina NovaSeq 6000. The source provides gene counts. Expression plots use log2(CPM + 1).",
        )
    },
    "GSE298999": {
        "GPL34817": (
            "ncounter",
            "hyb_protocol",
            "nCounter",
            "nCounter XT autoimmune profiling panel. The matrix retains the deposited normalized scale.",
        )
    },
    "GSE307405": {
        "GPL36225": (
            "ncounter",
            "scan_protocol",
            "nCounter",
            "Targeted gene expression measured on the nCounter platform.",
        )
    },
    "GSE313751": {
        "GPL36421": (
            "ncounter",
            "hyb_protocol",
            "nCounter",
            "Direct RNA hybridization with the nCounter system.",
        )
    },
    "GSE68306": {
        "GPL20111": (
            "ncounter",
            "scan_protocol",
            "nCounter",
            "miRNA assay using the nCounter system v1.",
        )
    },
    "GSE81279": {
        "GPL21847": (
            "ncounter",
            "overall_design",
            "nCounter",
            "Human Immunology Kit v2. This matrix contains transcript measurements, separate from the microbiome data.",
        )
    },
    "GSE85307": {
        "GPL19162": (
            "qpcr",
            "extract_protocol_ch1",
            "TaqMan",
            "TaqMan miRNA assays. The deposited normalized Ct values have not been converted to expression fold changes.",
        ),
        "GPL6244": (
            "chip",
            "scan_protocol",
            "Affymetrix",
            "Affymetrix GeneChip. CEL files were processed with RMA on a log2 scale.",
        ),
    },
}


def build():
    rows = []
    for i, rr in records.items():
        proj = rr["project"]
        acc = proj.split("/")[-1]
        if acc not in EVIDENCE:
            continue
        gpls = EVIDENCE[acc]
        assert (
            rr["assay"] == "Microarray"
            and rr["project"] == "GEO/" + acc
            and set(gpls) == set(rr["platform"])
        )
        assert sorted(v["matrix_key"] for v in byid[i]) == sorted(
            v["key"] for v in M[i]["matrices"]
        )
        assert len(gpls) == len(byid[i])
        for gpl, (tag, field, needle, note) in gpls.items():
            meta = source(i, gpl)
            assert any(
                re.search(r"\b" + re.escape(needle) + r"\b", v, re.I) for v in meta[field]
            ), (i, gpl, field)
            if acc == "GSE229605":
                # GEO GPL33340 platform title checked in official NCBI source, cross-checked against series.
                assert rawfiles[proj] and any(
                    "nsolver" in v.casefold() for v in meta["data_processing"]
                )
            if acc == "GSE294059":
                assert set(meta["instrument_model"]) == {"Illumina NovaSeq 6000"}
                assert meta["supplementary_file"][0].endswith(
                    "/GSE294059_RNAseq-human-count.csv.gz"
                )
            if acc == "GSE298999":
                assert any(
                    f.endswith("/GSE298999_normalized.txt.gz") for f in meta["supplementary_file"]
                )
            if gpl == "GPL19162":
                assert any("CT_QNORM" in v for v in meta["data_processing"])
            (m,) = [
                v
                for v in byid[i]
                if v["platform"] == gpl
                or (acc in ("GSE298999", "GSE294059") and v["platform"] == "Gene symbols")
            ]
            k = m["matrix_key"]
            (mm,) = [a for a in M[i]["matrices"] if a["key"] == k]
            assert (int(m["source_rows"]), int(m["sample_columns"])) == (mm["measured"], mm["n"])
            assert B.matrix(k)[0].shape == (mm["measured"], mm["n"])
            assert m["study_url"] == "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=" + acc
            rows.append(
                dict(
                    idx=i,
                    study=acc,
                    registry_assay=rr["assay"],
                    matrix=k,
                    source_platform=gpl,
                    technology=tag,
                    features=m["source_rows"],
                    columns=m["sample_columns"],
                    analysis_units=mm["units"],
                    evidence=field,
                    description=note,
                    study_url=m["study_url"],
                    platform_url=m["study_url"].replace(acc, gpl),
                    matrix_link="/assay?idx=" + i + "&key=" + k,
                )
            )
    assert set(r["study"] for r in rows) == set(EVIDENCE)
    assert len(set(r["matrix"] for r in rows)) == len(rows)
    assert Counter(r["technology"] for r in rows) == {
        "ncounter": 17,
        "qpcr": 2,
        "rnaseq": 1,
        "chip": 1,
    }
    confirm("1155", "GSE294059_RNAseq-human-count.csv.gz", ",")
    confirm("1158", "GSE298999_normalized.txt.gz", "\t")
    with (D / "sources.tsv").open("w", newline="", encoding="utf-8-sig") as f:
        w = csv.DictWriter(f, fieldnames=rows[0], delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    print(
        len(rows),
        "verified matrices in",
        len(EVIDENCE),
        "records",
        Counter(r["technology"] for r in rows),
    )


if __name__ == "__main__":
    build()
