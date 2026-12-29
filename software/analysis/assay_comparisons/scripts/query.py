"""Read-only JSON for HiMOHub assay and bulk comparison evidence. Only fixed SQL and bound parameters."""

from base import *
import argparse

parser = argparse.ArgumentParser()
parser.add_argument(
    "tool",
    choices=[
        "coverage",
        "models",
        "evidence",
        "methyl",
        "genetics",
        "integration",
        "registry",
        "candidates",
    ],
)
parser.add_argument("--gene", default="")
parser.add_argument("--feature", default="")
parser.add_argument("--disease", default="")
parser.add_argument("--project", default="")
parser.add_argument("--limit", type=int, default=10)
a = parser.parse_args()
if not 1 <= a.limit <= 500:
    parser.error("limit must be 1–500")
c = db(ROOT / "assay_comparisons.sqlite")
c.execute("pragma query_only=ON")


def get(sql, params=()):
    return [dict(x) for x in c.execute(sql + " LIMIT ?", (*params, a.limit))]


dx = a.disease
if dx:
    v = list(c.execute("select disease_id from diseases where disease_id=? or disease=?", (dx, dx)))
    if len(v) != 1:
        parser.error("Give one exact disease name or code, e.g. 08.01")
    dx = v[0][0]
g = a.gene.strip()
if a.tool in ("genetics", "integration") and not g:
    parser.error("--gene required")
if a.tool in ("evidence", "methyl") and not (g or a.feature):
    parser.error("Choose --gene or --feature")
if a.tool == "registry" and not a.project:
    parser.error("--project required")
if a.tool in ("integration", "candidates", "genetics") and (a.disease or a.feature or a.project):
    parser.error("No clinical filter for the cross-study tools")
if a.tool == "coverage":
    r = get('select * from diseases where (?="" or disease_id=?)order by disease_id', (dx, dx))
elif a.tool == "registry":
    r = get(
        'select *from bulk_registry where project=? or substr(project,instr(project,"/")+1)=?',
        (a.project, a.project),
    )
elif a.tool == "models":
    r = get(
        'select * from comparison where (?="" or disease_id=?)and (?="" or project=? or substr(project,instr(project,"/")+1)=?) order by id',
        (dx, dx, a.project, a.project, a.project),
    )
elif a.tool == "genetics":
    k = "ensembl" if g.startswith("ENSG") else "gene"
    r = get(
        "select * from genetic_evidence where "
        + k
        + "=? order by adjusted is null,adjusted,nominal",
        (g,),
    )
elif a.tool == "integration":
    r = {
        t: get("select *from " + t + " where gene=?", (g,))
        for t in [
            "shared",
            "replication",
            "kidney",
            "cell_support",
            "heldout",
            "rna_methyl",
            "serum",
        ]
    }
elif a.tool == "candidates":
    r = get("select *from candidate order by q,gene")
else:
    where = []
    values = []
    if dx:
        where.append("disease_id=?")
        values.append(dx)
    if a.project:
        where.append('(project=? or substr(project,instr(project,"/")+1)=?)')
        values.extend([a.project, a.project])
    if g:
        where.append(
            "gene=?"
            if a.tool == "evidence"
            else "probe in (select probe from map_gene where gene=?)"
        )
        values.append(g)
    if a.feature:
        where.append("feature=?" if a.tool == "evidence" else "probe=?")
        values.append(a.feature)
    tab = "evidence" if a.tool == "evidence" else "methyl_evidence"
    r = get("select * from " + tab + " where " + " and ".join(where) + " order by fdr,p,id", values)
print(
    json.dumps(
        dict(
            resource="assay_comparisons_20261218",
            tool=a.tool,
            limit=a.limit,
            scope="Supplementary tables. Check unit, role, cohort overlap, outcome and multiplicity. A missing result gives no evidence of absence.",
            results=r,
        ),
        ensure_ascii=False,
        allow_nan=False,
    )
)
