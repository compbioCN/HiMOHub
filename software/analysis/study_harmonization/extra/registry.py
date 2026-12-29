from info import *
from summarize import *

flags = {}


def put(ks, why, status="review"):
    for k in ks.split():
        assert k in keys and k not in flags
        flags[k] = (status, why)


put("10948", "Four PB and synovial fluid samples but two people in SDRF; too few pairs")
put("12346", "Three libraries and three subject codes; insufficient contrast size")
put(
    "14192",
    "Three pairs; SDRF organ and cell type columns point to opposite tissues. Resolve before any tissue inference",
)
put(
    "14213",
    "RNA, ADT and hashtag libraries include pooled comparator tags; map singlet barcodes to individual subjects first",
)
put("15133", "Two matrices for 48 samples; subject-level demultiplexing is unresolved")
put("17238", "Six samples, three individuals; repeated biopsy design too small for paired model")
put("17641", "Nine intestinal time points from one patient; no independent subjects")
put(
    "9492",
    "Three paired blood and synovial fluid preparations plus two tissue specimens; insufficient pairs per site",
)
put("E-GEAD-473", "Two samples only; insufficient case-control replication")
put(
    "0c09fade",
    "GSE127969 twin study. TPM table unsuitable for count models; need pairing keys",
    "overlap",
)
put(
    "1dd552a5 5f1a1aee 38449aea c16a754f d3ac7c1b",
    "Previously quantified using GEO source; retain one representation only",
    "overlap",
)
put(
    "2433c1e4 415eb773 566d00b0 91674dcf c5ca43aa ea9f4ea7 d138a114 f8aa201c",
    "Linked GEO source retained for design review. Do not count HCA copy as independent",
    "overlap",
)
put(
    "50151324 783c9952",
    "Oral atlas sources linked to prior PD_gum. Duplicate verification required",
    "overlap",
)
put(
    "504e0cee", "Same Martin ileal lesion study as CD_paired; no independent replication", "overlap"
)
put(
    "2d4d89f2 5a54c617 8c4e43fb c0518445 cdabcf0b dcbb50d1 ec6476ee",
    "H5AD present, assigned to atlas-wide pipeline; other files not independent observations",
    "other_format",
)
put(
    "2d559a6e",
    "Multiple CellSeq run tables require per-well donor linkage; cannot count runs as patients",
)
put(
    "34c9a62c",
    "Processed smoking-contrast tables; verify disease labels independently of smoking and determine unit of measure",
)
put("453d7ee2", "Lung tumor stroma; no eligible non-neoplastic inflammatory comparator verified")
put(
    "457d0bfe 7f351a4c",
    "Raw droplet matrices require empty-droplet handling and barcode calling before any donor-level test",
)
put(
    "474a4229",
    "Pediatric combined matrices need barcode-to-subject joins and prior pediatric gut atlas overlap audit",
)
put(
    "5b5f05b7 c41dffbf ce7b12ba c893cb57",
    "Loom or aggregated files; no validated barcode-to-donor and group mapping in this analysis",
)
put("7880637a", "Macula files lack structured subject-to-disease metadata in the frozen inventory")
put(
    "8d566d35",
    "Pooled samples and replicate matrices; a replicate cannot be treated as an independent participant",
)
put(
    "b3938158",
    "Combined adult and developmental or disease contexts require separation before label adjudication",
)
put("b733dc1b", "Processed TPM and only four known donor codes; no count analysis")
put("c5f46615", "Combined processed archive lacks mapped subject metadata in snapshot")
put(
    "cae461de cd61771b",
    "Merged intestinal matrices spanning repeated sites. Audit overlap with existing CD/UC models before new ingestion",
)
put(
    "daf9d982",
    "Human and animal labels plus repeated file formats; individual-level mapping of lung preparations unresolved",
)
put(
    "e870ab56",
    "R object, heterogeneous disease labels; identify primary donor subset and assess COPD atlas overlap before modeling",
)
put(
    "f3825dfe",
    "Raw and normalized pediatric colitis tables. Individual-level coding and repeated samples need reconciliation",
)
put(
    "OMIX005734",
    "One large processed table without structured donor metadata or verified cell-to-patient key in snapshot",
)


def run():
    used = collections.defaultdict(list)
    for d in ["analysis", "descriptive"]:
        for row in tsv(here / d / "summary.tsv"):
            used[row["source"]].append((d, row))
    entries = []
    for k, p in keys.items():
        v = Pr[p]
        o = obs(k)
        if p in used:
            assert k not in flags
            status = used[p][0][0]
            why = " | ".join(q[1]["selection"] for q in used[p])
        else:
            status, why = flags[k]
        links = [
            q["project_a"] if q["project_b"] == p else q["project_b"]
            for q in C.execute(
                "select * from overlap_pairs where (project_a=? or project_b=?) and level!='context_only'",
                (p, p),
            )
        ]
        assert len(data(k)) == int(v["n_result"]), (k, len(data(k)), v["n_result"])
        entries.append(
            dict(
                project=p,
                disease_ids=v["disease_ids"],
                title=v["title"],
                status=status,
                jobs="|".join(q[1]["job"] for q in used[p]),
                reason=why,
                related="|".join(sorted(links)),
                n_result=len(data(k)),
                n_rows=len(o),
                subject_keys=len({q["subject_key"] for q in o if q["subject_key"]}),
                other_formats=v["source_registry_flags"],
                source_url=v["study_url"],
            )
        )
    assert len(entries) == 64
    tab(here / "registry.tsv", entries)
    print(collections.Counter(q["status"] for q in entries))


if __name__ == "__main__":
    run()
