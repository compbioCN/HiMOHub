"""Link all GEO accessions to dispositions. Never infer sample numbers from files."""

from summarize import *
from plan import *
from unknown import pr

special = {}


def flag(why, gs):
    for g in gs.split():
        assert g not in special
        special[g] = why


flag(
    "Source tissue has no matched healthy group in this design; need a within-disease question or external comparator",
    "154775 159117 196341 216245 260796 269390 280528 296447 158432",
)
flag(
    "Two control donors or fewer per stratum, unmatched groups or <4 pairs in the proposed contrast",
    "109449 155850 157477 159677 175526 217906 223138 273109 275259 295706 299838 320020",
)
flag(
    "Pooling, hashing or merged matrix requires barcode-to-donor mapping before DE",
    "184582 207502 227691 266852 275145 282570 286911",
)
flag(
    "Overlapping source risk with prior HCA/other cohorts; subject linkage unresolved",
    "114374 116222 127969 157278 165045 202052 220116 278330 328264 95450",
)
flag(
    "Contains multiple species or tumor context; select independent non-tumor human material first",
    "134520 150672 163633 204762 234592 306154",
)
flag(
    "Repeated or multi-site biopsies, multiple fractions or timepoints require a linked subject and tissue design",
    "144744 148837 163314 164985 169136 179633 194078 208161 221648 225199 227781 233844 233917 235711 236099 240441 242086 248121 261706 262645 266616 276503 277276 282122 298871 324824 334533",
)
flag(
    "Biological group and chemistry or processing confounded; require technical adjustment or new comparison",
    "180885 303859",
)
flag("Model system; separate from primary tissue", "152999")
flag(
    "Requires droplet calling or reference/feature validation before pseudobulk",
    "156776 212721 214088 244781 296912",
)
flag("Annotation and tissue labels need adjudication", "228148")
flag(
    "Mixed assays, stimulation or tagged libraries require explicit RNA/subject alignment",
    "133028 146046 146170 171741 205501 207633 277496 280714 301689 332577",
)
flag(
    "Author labels allow composition summaries. Fractional log expression in MTX and per-sample files, no count-based DE",
    "162335",
)
flag("GSE345981 RNA and antibody layers referred to companion multi-omics analysis", "345981")
flag(
    "Cohort-level mixed treatment or subgroup structure needs dedicated comparison",
    "164015 249584 260461 271188 278661 286068 293580 302339 329513",
)


def main():
    indexed = collections.defaultdict(list)
    links = collections.defaultdict(list)
    for d in ["analysis", "descriptive"]:
        for r in tsv(here / d / "summary.tsv"):
            indexed[r["source"]].append((d, r))
    for row in C.execute("select * from overlap_pairs"):
        if row["level"] == "context_only":
            continue
        a, b = row["project_a"], row["project_b"]
        links[a].append(b)
        links[b].append(a)
    for a, b in [("151177", "183047"), ("249622", "249793")]:
        links[gse(a)].append(gse(b))
        links[gse(b)].append(gse(a))
    out = []
    for g, m in design().items():
        k = gse(g)
        v = pr[g]
        xx = results(g)
        forms = collections.Counter(r["format"] for r in xx)
        states = collections.Counter(r["disposition"] for r in xx)
        codes = collections.Counter()
        for r in samples(g):
            for q in json.loads(r["characteristics_json"]):
                f, _, val = q.partition(": ")
                if re.search("donor|individual|subject id|patient id|participant", f, re.I):
                    codes[f] += 1
        status = ""
        jobs = ""
        why = ""
        if indexed[k]:
            states0 = set(t for t, r in indexed[k])
            assert len(states0) == 1
            status = next(iter(states0))
            jobs = "|".join(r["job"] for _, r in indexed[k])
            why = " | ".join(dict.fromkeys(r["selection"] for _, r in indexed[k]))
        elif v["formal_groups"] or v["descriptive_groups"]:
            jobs = "|".join(p for p in [v["formal_groups"], v["descriptive_groups"]] if p)
            status = "previous_" + ("analysis" if v["formal_groups"] else "descriptive")
            why = "Already processed in shared_controls; do not recount"
        elif v["study_atlas_overlap_needs_check"]:
            status = "prior_overlap"
            why = "Existing cohort overlaps " + v["study_atlas_overlap_needs_check"]
        elif g == "345981":
            status = "companion"
            why = special[g]
        elif int(m["h5ad"]) > 0:
            status = "other_format"
            why = "H5AD present, separate pipeline for this source"
        elif g == "162335":
            status = "composition_only"
            why = special[g]
        elif g in special:
            status = "design_review"
            why = special[g]
        elif int(m["n"]) < 6:
            status = "few_library_codes"
            why = (
                "Fewer than six GSM entries; no verified donor-resolved table for a 3+3 comparison"
            )
        elif forms["serialized_R"]:
            status = "object_review"
            why = "R object or mixed archive awaits raw count slot, human subject and annotation checks"
        elif forms["text_or_table"] and not (forms["10x_h5"] + forms["mtx"] + forms["archive"]):
            status = "table_review"
            why = "Not parsed in this batch; verify table scale, orientation, feature IDs, and linkage of cells to individuals"
        elif forms["archive"]:
            status = "archive_review"
            why = "Archive design unresolved, needs member-specific mapping to subject and clinical group"
        else:
            status = "candidate"
            why = "No validated subject-level clinical contrast yet. Retain for targeted curation"
        out.append(
            dict(
                project=k,
                disease_ids=m["dx"],
                title=m["title"],
                status=status,
                jobs=jobs,
                reason=why,
                related="|".join(sorted(set(links[k]))),
                n_gsm=m["n"],
                identity_fields="|".join(sorted(codes)),
                files=len(xx),
                formats=json.dumps(forms, sort_keys=True),
                file_flags=json.dumps(states, sort_keys=True),
                first_result=xx[0]["name"] if xx else "",
                source_url=v["source_url"],
            )
        )
    assert len(out) == len(Pr) == 252
    tab(here / "registry.tsv", out)
    print(collections.Counter(i["status"] for i in out))
    print("candidates", [r["project"] for r in out if r["status"] == "candidate"])


if __name__ == "__main__":
    main()
