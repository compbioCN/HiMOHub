"""Screen public study registry plus deposited public series metadata. No individual-level fields retained."""

from pathlib import Path
from collections import defaultdict, Counter
import json, csv, re, sys, gzip

D = Path(__file__).resolve().parent
W = D.parents[1]
sys.path.insert(0, str(W / "HiMOHub_step30/portal31"))
import server31 as c


def read(p):
    with p.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


records = {str(r["idx"]): r for r in c.public if r["assay"] == "Microarray"}
matrices = read(D.parent / "provenance244/public/microarray_provenance.tsv")
byid = defaultdict(list)
for m in matrices:
    i = m["matrix_key"].split("_")[0][1:]
    assert records[i]["project"] == m["project"]
    byid[i].append(m)
manifest = read(W / "HiMOHub_phase1/tables/manifest.tsv")
series = defaultdict(list)
rawfiles = defaultdict(set)
studies = {r["project"] for r in records.values()}
for v in manifest:
    for project in set(v["projects"].split("|")) & studies:
        if (
            v["source"] == "GEO"
            and v["name"].endswith("series_matrix.txt.gz")
            or (v["source"] == "GEO" and v["role"] == "series_matrix" and v["category"] == "result")
        ):
            series[project].append(v)
        if re.search(r"\.rcc(\.gz)?$", v["name"], re.I):
            rawfiles[project].add("RCC")
tags = {
    "nano": r"nano\s*string|\bncounter\b|\bnsolver\b|nanosting",
    "qpcr": r"\bq(?:RT[- ]?)?PCR\b|TaqMan|OpenArray|real[- ]time PCR|microfluidic.+PCR|\bPCR array|Fluidigm|RT[²2]\s+Profiler|mi[CS]cript",
    "seq": r"transcriptome sequencing|expression profiling by high throughput sequencing|RNA[- ]?seq|sequencing by synthesis",
    "protein": r"Olink|ELISA|immunoassay|protein array|cytokine array|protein microarray",
    "Norgen": r"GeoMx|NanoString digital spatial|digital spatial profil",
    "array": r"microarray|beadchip|affymetrix|agilent|genechip|beadarray|expression array|oligo array|array hybridiz",
}


def fields(v):
    # Keep technology matches at series level, never access or save expression values, labels or individuals.
    seen = defaultdict(set)
    gpl = []
    with gzip.open(v["path"], "rt", errors="replace") as f:
        for line in f:
            if line.startswith("!series_matrix_table_begin"):
                break
            name, _, content = line.partition("\t")
            if name == "!Series_platform_id":
                gpl += re.findall(r"GPL\d+", content)
            if name not in (
                "!Series_title",
                "!Series_summary",
                "!Series_overall_design",
                "!Sample_extract_protocol_ch1",
                "!Sample_label_protocol_ch1",
                "!Sample_hyb_protocol",
                "!Sample_scan_protocol",
                "!Sample_data_processing",
            ):
                continue
            content = " ".join(set(content.split("\t")))
            for label, pattern in tags.items():
                if re.search(pattern, content, flags=re.I):
                    seen[label].add(name.replace("!Sample_", "").replace("!Series_", ""))
    return gpl, {k: sorted(v) for k, v in seen.items()}


def run():
    print(
        "Study count",
        len(records),
        "source",
        len(byid),
        "multi",
        sum(len(v) > 1 for v in byid.values()),
        "geo series count",
        len(series),
    )
    print(
        "assets",
        {
            k: str(v).split("/code/")[-1]
            for k, v in c.assets.items()
            if k in ("catalog.js", "main.js", "bk31.js", "assay14.js", "metadata44.js")
        },
    )
    report = {}
    for i, r in records.items():
        project = r["project"]
        items = [m["platform"] for m in byid[i]]
        hits = {k: ["title"] for k, v in tags.items() if re.search(v, r["title"], re.I)}
        for v in series[project]:
            gpl, src = fields(v)
            for k, why in src.items():
                hits[k] = sorted(set(hits.get(k, []) + why))
        if rawfiles[project]:
            hits["RCC"] = ["supplementary file"]
        report[i] = {
            "project": project,
            "platforms": items,
            "registry": r["platform"],
            "counts": [int(m["source_rows"]) for m in byid[i]],
            "files": len(series[project]),
            "keywords": hits,
        }
        if (set(hits) - {"array"}) or min(report[i]["counts"] or [0]) < 1800:
            print(
                i,
                project,
                ",".join(items) or ",".join(r["platform"]),
                ",".join(map(str, report[i]["counts"])),
                ",".join(hits) or "-",
            )
    print(Counter(y for r in report.values() for y in r["keywords"]))
    (D / "screen.json").write_text(json.dumps(report, separators=(",", ":")))


if __name__ == "__main__":
    run()
