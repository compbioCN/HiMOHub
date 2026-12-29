"""Local, read-only evidence queries. No matching gene is distinct from a null effect."""

from pathlib import Path
import argparse, csv, json, sqlite3, sys

p = argparse.ArgumentParser(description="HiMOHub bulk expression evidence · exploratory")
group = p.add_mutually_exclusive_group()
group.add_argument("--gene", help="Exact gene symbol, case insensitive")
group.add_argument(
    "--scores", action="store_true", help="Report within-study score contrasts (default)"
)
group.add_argument("--joint", action="store_true", help="List genes with directional IUT BH < 0.05")
p.add_argument("--project", help="Accession or full project key e.g. GSE16134")
p.add_argument("--json", action="store_true", help="JSON for machine consumption")
p.add_argument(
    "--db", type=Path, default=Path(__file__).resolve().parents[1] / "HiMOHub_bulk.sqlite"
)
a = p.parse_args()
conn = sqlite3.connect(a.db.resolve().as_uri() + "?mode=ro&immutable=1", uri=True)
conn.row_factory = sqlite3.Row
conn.execute("PRAGMA query_only=ON")
params = []
if a.joint:
    if a.project:
        p.error("Joint inference uses all three discovery comparisons.")
    sql = "SELECT * FROM v_cross_disease WHERE joint_significant=1 ORDER BY iut_bh,symbol"
else:
    base = "project,disease_name,tissue,role,contrast,unit,n1,n0,n_model_units"
    if a.gene is not None:
        sql = f"SELECT symbol,feature,{base},effect,se,lo,hi,p,fdr,panel_direction,file_id FROM v_gene_evidence WHERE symbol=? COLLATE NOCASE"
        params.append(a.gene.strip())
    else:
        sql = f"SELECT {base},family,n_found,n_panel,estimate,se,lo,hi,p,q_family,file_id FROM v_scores WHERE 1"
    if a.project is not None:
        sql += " AND (project=? COLLATE NOCASE OR substr(project,instr(project,'/')+1)=? COLLATE NOCASE)"
        params.extend([a.project.strip()] * 2)
    sql += " ORDER BY project,contrast"
result = conn.execute(sql, params)
rows = [dict(r) for r in result]
if a.json:
    print(
        json.dumps(
            dict(status="ok" if rows else "no_match", n_rows=len(rows), rows=rows),
            ensure_ascii=False,
            allow_nan=False,
        )
    )
else:
    w = csv.DictWriter(
        sys.stdout,
        fieldnames=[i[0] for i in result.description],
        delimiter="\t",
        lineterminator="\n",
    )
    w.writeheader()
    w.writerows(rows)
    if not rows:
        print("未匹配到已检验的记录。请核对编号、基因符号和覆盖率。", file=sys.stderr)
conn.close()
