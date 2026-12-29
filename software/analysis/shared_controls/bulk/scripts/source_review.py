"""Keep modeled, held and overlapping series traceable without patient-level linkage."""

from common import *

inputs = read("matrix_review.tsv")
contrasts = read("contrasts.tsv")
manual = {
    "GSE224044": "two near-identical sample pairs, <3 distinct columns per group",
    "GSE87466": "87 shared subject labels and 108 high-correlation pairs with GSE92415",
    "GSE243173": "sensitivity only; source label and mapping inconsistencies",
    "GSE10406": "excluded one column with >10% missing probes",
    "GSE75214": "same accession family as GSE59071 and potential specimen reuse in GSE48958 and GSE102133",
    "GSE112366": "overlapping subject labels with GSE207022",
    "GSE48958": "sensitivity only; possible overlap with GSE75214",
    "GSE102133": "sensitivity only; possible overlap with GSE75214",
}
staged = {r["project"]: r for r in read("staged.tsv")}
rows = []
for rec in inputs:
    g = rec["accession"]
    p = "GEO/" + g
    n = sum(x["project"] == p for x in contrasts)
    (r,) = q("select accession,title,study_url,pmid,bioproject from studies where project=?", p)
    r.update(
        n_contrasts=n,
        decision="included" if n else "held",
        detail=manual.get(g, "see contrast notes" if n else rec["status"]),
        file_id=staged[p]["file_id"],
        sha256=staged[p]["sha256"],
    )
    rows.append(r)
assert len(rows) == 47 and sum(x["n_contrasts"] > 0 for x in rows) == 40
write("source_decisions.tsv", rows)
# All measured values for discovery five-gene set, including unmeasured entries.
focus = {
    r["symbol"]: int(r["direction"])
    for r in q("select symbol,direction from discovery where iut_bh<0.05")
}
rr = []
for batch, design, markers in [
    ("initial_atlas", read(p3 / "bulk/contrasts.tsv"), read(p3 / "bulk/markers.tsv")),
    ("shared_controls", contrasts, read("markers.tsv")),
]:
    d = {(x["contrast"], x["symbol"]): x for x in markers}
    for x in design:
        if x["tissue"] != "synovium" or x["disease_id"] != "01.01":
            continue
        for gene, direction in sorted(focus.items()):
            v = d.get((x["contrast"], gene))
            rr.append(
                dict(
                    batch=batch,
                    contrast=x["contrast"],
                    project=x["project"],
                    group1=x["group1"],
                    group0=x["group0"],
                    block=x["block_id"],
                    gene=gene,
                    discovery_cohort_direction=direction,
                    effect=v["effect"] if v else "",
                    fdr=v["fdr"] if v else "",
                    same_sign=int(np.sign(float(v["effect"])) == direction) if v else "",
                )
            )
write("synovium_five.tsv", rr)
