"""Compare covered GEO inputs with all projects in the phase-three inventory."""

from summarize import *
import json

reg = []
qc = []
provenance = []
used = {
    mode: {r["file_id"] for r in tsv(here / mode / "libraries.tsv")}
    for mode in ("analysis", "descriptive")
}
both = used["analysis"] | used["descriptive"]
S = {mode: tsv(here / mode / "summary.tsv") for mode in used}
qids = collections.defaultdict(set)
for row in tsv(P / "analysis" / "summary.tsv"):
    qids[row["source"]].add(row["job"])
flags = collections.defaultdict(set)
for r in C.execute('select * from overlap_pairs where level!="context_only"'):
    for p, z in ((r["project_a"], r["project_b"]), (r["project_b"], r["project_a"])):
        if p in Pr and z in qids:
            flags[p].update(qids[z])
gsm = {
    r["sample_id"]: r["project"]
    for r in C.execute("select distinct sample_id,project from geo_samples")
    if r["project"] in Pr
}
for g, x in sorted(Pr.items()):
    files = [r for r in Y[g] if r["category"] == "result"]
    n = collections.Counter(r["format"] for r in files)
    rs = [r for r in files if r["format"] in ("mtx", "10x_h5", "text_or_table", "archive")]
    mtq = collections.Counter(r["mtx_match"] for r in rs if r["format"] == "mtx")
    hq = collections.Counter(r["h5_status"] for r in rs if r["format"] == "10x_h5")
    modes = {
        mode: "|".join(row["job"] for row in summary if row["source"] == g)
        for mode, summary in S.items()
    }
    u = collections.Counter()
    for r in rs:
        k = r["file_id"]
        tag = r["format"]
        key = re.match(r"^(GSM\d+)\b", r["name"].replace("_", " "))
        code = key[1] if key and gsm.get(key[1]) == g else ""
        state = "+".join(what for what in used if k in used[what])
        if not state:
            if r["disposition"] != "screened":
                state = r["disposition"]
            elif flags[g]:
                state = "study_atlas_overlap_check"
            elif tag == "mtx" and r["mtx_match"] != "dimensions_match":
                state = "check_mtx"
            elif tag == "10x_h5" and r["h5_status"] != "ok":
                state = "check_h5"
            elif tag == "text_or_table":
                state = "check_table_role"
            elif tag == "archive":
                state = "check_archive"
            else:
                state = "check_donor_type_and_design"
        u[state] += 1
        qc.append(
            dict(
                project=g,
                file_id=k,
                name=r["name"],
                kind=tag,
                header_type=r["detected"],
                gsm=code,
                group_role=state,
                shape_check=r["mtx_match"] or r["h5_status"],
                columns=r["matrix_columns_or_rows"],
                bytes=r["actual_bytes"],
                flags=r["flags"],
            )
        )
    reg.append(
        dict(
            project=g,
            disease_ids=x["disease_ids"],
            diseases=x["diseases"],
            mtx=n["mtx"],
            mtx_match=mtq["dimensions_match"],
            h5=n["10x_h5"],
            h5_ok=hq["ok"],
            gzip_text=n["text_or_table"],
            archive=n["archive"],
            candidate_files=len(rs),
            unique_GSM=x["n_gsm"],
            analysis_matrices=u["analysis"] + u["analysis+descriptive"],
            descriptive_only_matrices=u["descriptive"],
            formal_groups=modes["analysis"],
            descriptive_groups=modes["descriptive"],
            study_atlas_overlap_needs_check="|".join(sorted(flags[g])),
            project_flags=x["source_registry_flags"],
            source_url=x["study_url"],
        )
    )
    if any(modes.values()):
        v = C.execute(
            "select title,doi,pmid,bioproject,study_url from studies where project=?", (g,)
        ).fetchone()
        source = C.execute(
            "select distinct file_id from geo_samples where project=?", (g,)
        ).fetchall()
        for a in source:
            key = a["file_id"]
            if key in F:
                cp(key)
            provenance.append(
                dict(project=g, **dict(v), gsm_source=key, sha256=sha(key) if key in F else "")
            )
assert {
    r["file_id"] for r in qc if "analysis" in r["group_role"] or "descriptive" in r["group_role"]
} == both
assert len(reg) == 252 and all(r["file_id"] in F for r in qc)
save("geo_projects", reg)
save("matrix_review", qc)
save("design_sources", provenance)
cnt = collections.Counter(r["kind"] for r in {r["file_id"]: r for r in qc}.values())
q = dict(
    GEO_projects=len(reg),
    indexed_files=len(F),
    reviewed_project_file_relations=len(qc),
    selected_formats=dict(cnt),
    formal=len(used["analysis"]),
    descriptive_only=len(used["descriptive"] - used["analysis"]),
    shared_inputs=len(used["descriptive"] & used["analysis"]),
    unique_matrices=len(both),
    projects_used=sum(any((r["formal_groups"], r["descriptive_groups"])) for r in reg),
)
print(q)
(here / "review.json").write_text(json.dumps(q, indent=2) + "\n")
