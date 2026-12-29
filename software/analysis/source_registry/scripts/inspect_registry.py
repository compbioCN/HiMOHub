"""Read-only starter queries for the local registry. No network requests, no changes."""

from pathlib import Path
import argparse, sys, csv, sqlite3

root = Path(__file__).resolve().parents[1]
a = argparse.ArgumentParser(description="HiMOHub 第一阶段只读查询。输出为 TSV。")
g = a.add_mutually_exclusive_group()
g.add_argument("--disease", help="按病种编号查看项目，如 08.01")
g.add_argument("--files", help="按来源和编号查看文件，如 GEO/GSE283882")
g.add_argument(
    "--table",
    choices=[
        "summary",
        "groups",
        "pilots",
        "oral",
        "pending",
        "priority",
        "mtx",
        "system",
        "coverage",
    ],
    default="summary",
)
args = a.parse_args()
db = sqlite3.connect((root / "source_registry.sqlite").as_uri() + "?mode=ro&immutable=1", uri=True)
db.execute("PRAGMA query_only=ON")
q = {
    "summary": "SELECT disposition,count(*) files,round(sum(actual_bytes)/1.0e9,3) decimal_GB FROM v_assets GROUP BY disposition ORDER BY 2 DESC",
    "groups": "SELECT * FROM v_modality_summary ORDER BY projects DESC",
    "pilots": "SELECT project,tissue,treatment,count(distinct subject_key) subject_codes,count(*) expression_columns,count(distinct time) visits FROM v_pilot_qc GROUP BY 1,2,3",
    "oral": "SELECT phenotype,count(*) n_specimens,status FROM v_oral_assays GROUP BY 1,3",
    "pending": "SELECT name,source_state,expected_bytes,actual_bytes AS at_probe FROM v_assets WHERE disposition='defer'",
    "priority": "SELECT c.project,d.disease,c.tissue,c.n_case_codes,c.n_healthy_codes,q.modalities,c.triage FROM contrast_triage c JOIN project_qc q USING(project) JOIN diseases d ON d.disease_id=c.disease_id WHERE c.triage='review_design_first' ORDER BY c.project",
    "mtx": "SELECT check_result, count(*) matrices FROM mtx_qc GROUP BY 1",
    "system": "SELECT d.system,count(distinct d.disease_id) planned,count(distinct pm.disease_id) linked,count(distinct pm.project) projects FROM diseases d LEFT JOIN project_modalities pm USING(disease_id) GROUP BY d.system ORDER BY min(d.disease_id)",
    "coverage": "SELECT * FROM v_disease_summary ORDER BY disease_id",
}
if args.disease:
    res = db.execute(
        "SELECT DISTINCT q.project,q.modalities,q.review_stage,q.screened_results,q.block_projects,q.review_flags,q.title FROM project_qc q JOIN project_modalities p ON p.project=q.project WHERE p.disease_id=? ORDER BY 1",
        (args.disease,),
    )
elif args.files:
    res = db.execute(
        "SELECT DISTINCT file_id,name,category,disposition,flags,review_path FROM v_project_files WHERE project=? ORDER BY name",
        (args.files,),
    )
else:
    res = db.execute(q[args.table])
w = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
w.writerow(d[0] for d in res.description)
for row in res:
    if args.files and row[-1]:
        row = (*row[:-1], str(root / row[-1]))
    w.writerow(row)
db.close()
