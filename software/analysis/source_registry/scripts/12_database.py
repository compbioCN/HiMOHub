"""Build a portable, local SQLite registry; keep lexical IDs exact and missing values NULL."""

from pathlib import Path
import sqlite3, csv, gzip, collections, sys, os, itertools, datetime, json, hashlib, re

R = Path(__file__).resolve().parents[1]
T = R / "tables"
csv.field_size_limit(64 * 1024**2)
temp = R / "HiMOHub.building.db"
if temp.exists():
    raise RuntimeError("Previous temporary database exists. Inspect before rebuilding.")
db = sqlite3.connect(temp)
db.execute("pragma temp_store=MEMORY")
db.execute("pragma synchronous=NORMAL")
db.execute("pragma cache_size=-160000")


def q(s):
    return '"' + s.replace('"', '""') + '"'


pks = {
    "contrast_triage": "project disease_id tissue",
    "oral_assay_links": "specimen_code",
    "oral_cite_links": "project specimen_code",
    "oral_matrix_qc": "file_id",
    "pilot_matrix_qc": "file_id",
    "pilot_column_qc": "file_id data_col_1based",
    "studies": "project",
    "manifest": "file_id",
    "diseases": "disease_id",
    "probes": "file_id",
    "project_qc": "project",
    "split_guard": "project",
    "file_index": "file_id",
    "geo_shared": "sample_id",
    "observations": "obs_id",
    "geo_projects": "project",
    "mtx_qc": "file_id",
    "h5_inventory": "file_id",
    "gwas_headers": "file_id",
    "geo_samples": "project sample_id",
    "project_modalities": "project disease_id modality",
    "paired_visits": "project sample_id",
    "corrections": "file_id",
}
number = set(
    "rna_col_1based methyl_col_1based both_at_least_3_gsm expected_bytes actual_bytes deferred links_ok links_total container_items n_columns matrix_rows matrix_cols matrix_entries observations aggregated_cells data_col_1based source_row files result_files screened_result_files pending_files files screened_results mouse_files structural_holds block_projects gsm donor_codes shared_gsm observation_rows paired_rows n_rows case_gsm healthy_label_gsm barcode_rows feature_rows entries columns peak_count probe_count line".split()
)


def rowcount(query):
    return db.execute(query).fetchone()[0]


def val(x):
    return x if x.strip() else None


results = {}
for p in sorted(T.glob("*.tsv*")):
    if not re.match(r"^[a-z0-9_]+\.tsv(\.gz)?$", p.name):
        continue
    name = p.name.split(".")[0]
    with gzip.open(p, "rt", newline="") if p.name.endswith(".gz") else p.open(newline="") as f:
        r = csv.reader(f, delimiter="\t")
        fields = next(r)
        assert len(fields) == len(set(fields))
        typ = (
            lambda v: "INTEGER"
            if v in number or v.startswith(("n_", "has_"))
            else (
                "REAL"
                if v
                in (
                    "pasi",
                    "mayo",
                    "das28",
                    "time_days",
                    "column_sum",
                    "median_column_sum",
                    "minimum",
                    "median",
                    "q99",
                    "maximum",
                )
                else "TEXT"
            )
        )
        columns = [q(k) + " " + typ(k) for k in fields]
        if name in pks:
            columns.append("PRIMARY KEY (" + ",".join(q(k) for k in pks[name].split()) + ")")
        db.execute("CREATE TABLE " + q(name) + " (" + ",".join(columns) + ")")

        def iterator():
            for j, row in enumerate(r, 2):
                if len(row) != len(fields):
                    raise ValueError((p, j, len(row), len(fields)))
                yield tuple(map(val, row))

        db.executemany(
            "INSERT INTO " + q(name) + " VALUES (" + ",".join("?" * len(fields)) + ")", iterator()
        )
        for col in set(fields) & set(
            "file_id project project_a project_b disease_id sample_id subject_key tissue donor_id block_id".split()
        ):
            if pks.get(name, "").split()[:1] == [col]:
                continue
            db.execute(f"CREATE INDEX {q(name + '_' + col)} ON {q(name)}({q(col)})")
        results[name] = rowcount("select count(*) from " + q(name))
        print(name, results[name], flush=True)
db.executescript("""
CREATE VIEW v_assets AS
 SELECT m.file_id,m.name,m.source,m.category,m.modality,m.expected_bytes,p.actual_bytes,p.state AS source_state,
  p.check_level,f.disposition,f.flags,m.path AS original_path,f.normalized_relative,
  CASE WHEN f.disposition IN ('screened','annotation') THEN coalesce(f.normalized_relative,m.path) END AS review_path
 FROM manifest m JOIN probes p USING(file_id) JOIN file_index f USING(file_id);
CREATE VIEW v_project_files AS
 SELECT DISTINCT l.project,l.disease_id,l.disease,l.modality AS project_label,a.* FROM links l JOIN v_assets a USING(file_id)
 WHERE l.disease_id IS NOT NULL;
CREATE VIEW v_periodontitis AS
 SELECT DISTINCT q.* FROM project_qc q JOIN project_modalities p ON q.project=p.project WHERE p.disease_id='08.01';
CREATE VIEW v_qc_queue AS
 SELECT q.project,q.title,q.review_stage,q.review_flags,q.disease_ids,q.modalities,q.block_id,q.block_projects,q.observation_rows,q.deferred
 FROM project_qc q WHERE q.review_flags IS NOT NULL OR q.review_stage NOT IN ('paired_pilot','genetic_summary');
CREATE VIEW v_paired_columns AS
 SELECT p.*,a.review_path,a.disposition FROM paired_visits p JOIN v_assets a USING(file_id);
CREATE VIEW v_cohort_completeness AS
 SELECT project,unit,source_table,count(*) AS records,count(distinct sample_id) AS local_sample_labels,
 count(distinct subject_key) AS local_subject_labels,count(tissue) AS with_tissue,count(treatment) AS with_treatment,
 count(response) AS with_response,sum(review_state='hold') AS hold_rows FROM observations GROUP BY project,unit,source_table;
CREATE VIEW v_disease_summary AS
 SELECT d.disease_id,d.system,d.disease,count(distinct p.project) AS project_labels,
 count(distinct CASE WHEN q.study_class='patient_associated' THEN p.project END) AS clinical_labels,
 count(distinct CASE WHEN q.study_class='genetic_summary' THEN p.project END) AS genetics_labels,
 count(distinct CASE WHEN q.observation_rows>0 THEN p.project END) AS with_observations,
 count(distinct CASE WHEN q.block_projects>1 THEN p.project END) AS split_review,
 count(distinct CASE WHEN q.deferred>0 THEN p.project END) AS pending_projects
 FROM diseases d LEFT JOIN project_modalities p USING(disease_id) LEFT JOIN project_qc q ON p.project=q.project GROUP BY d.disease_id;
CREATE VIEW v_modality_summary AS
 SELECT pm.modality,count(distinct pm.project) AS projects,count(distinct pm.disease_id) AS diseases,
 count(distinct CASE WHEN pm.screened_result_files>0 THEN pm.project END) AS projects_with_screened_file,
 count(distinct CASE WHEN pm.pending_files>0 THEN pm.project END) AS pending_projects
 FROM project_modalities pm GROUP BY pm.modality;
CREATE VIEW v_oral_assays AS
 SELECT o.*,a.review_path AS rna_path,b.review_path AS methyl_path
 FROM oral_assay_links o JOIN v_assets a ON a.file_id=o.rna_file JOIN v_assets b ON b.file_id=o.methyl_file;
CREATE VIEW v_oral_cite AS
 SELECT c.*,a.check_result AS adt_check,b.check_result AS rna_check,a.matrix_cols AS adt_barcodes,b.matrix_cols AS rna_barcodes
 FROM oral_cite_links c JOIN mtx_qc a ON c.adt_file=a.file_id JOIN mtx_qc b ON c.rna_file=b.file_id;
CREATE VIEW v_pilot_qc AS
 SELECT p.project,p.subject_key,p.sample_id,p.tissue,p.time,p.time_unit,p.treatment,p.endpoint,p.response,p.pasi,p.mayo,p.das28,
 p.file_id,p.data_col_1based,p.matrix_column,p.review_path,c.n_features,c.n_nonfinite,c.n_negative,c.n_noninteger,c.n_positive,
 c.column_sum,c.median,c.q99,c.qc_flags FROM v_paired_columns p JOIN pilot_column_qc c USING(project,file_id,sample_id,data_col_1based);

""")
test = {
    "no_missing_probe": "SELECT count(*) FROM manifest LEFT JOIN probes USING(file_id) WHERE probes.file_id is null",
    "file_mapping": "SELECT count(*) FROM file_index LEFT JOIN manifest USING(file_id) WHERE manifest.file_id IS NULL",
    "linkage": "SELECT count(*) FROM links l LEFT JOIN studies s ON l.project=s.project WHERE disease_id IS NOT NULL AND s.project IS NULL",
    "medical_codes": "SELECT count(*) FROM links LEFT JOIN diseases USING(disease_id) WHERE links.disease_id IS NOT NULL AND diseases.disease_id IS NULL",
    "oral_mappings": "SELECT count(*) FROM v_oral_assays WHERE rna_path IS NULL OR methyl_path IS NULL",
    "oral_cite": "SELECT count(*) FROM v_oral_cite WHERE status='same_order' AND adt_barcodes!=rna_barcodes",
    "paired_coordinates": "SELECT count(*) FROM paired_visits p LEFT JOIN pilot_column_qc c USING (file_id,project,sample_id,data_col_1based) WHERE c.file_id IS NULL",
    "contrast_consistency": "SELECT count(*) FROM geo_contrast_leads c LEFT JOIN contrast_triage t USING(project,disease_id,tissue,case_gsm,healthy_label_gsm) WHERE t.project IS NULL",
    "contrast_disease": "SELECT count(*) FROM geo_contrast_leads g LEFT JOIN diseases d USING(disease_id) WHERE d.disease_id IS NULL",
    "no_unresolved_formats": "SELECT count(*) FROM corrections WHERE outcome='unresolved'",
    "paired_matrix": "SELECT count(*) FROM v_paired_columns WHERE review_path IS NULL",
    "paired_metadata": "SELECT count(*) FROM paired_visits p LEFT JOIN observations o ON o.project=p.project AND o.sample_id=p.sample_id AND p.subject_key=o.subject_key WHERE o.obs_id IS NULL",
    "sample_origin": "SELECT count(*) FROM observations o LEFT JOIN manifest m ON m.file_id=o.file_id LEFT JOIN studies s ON s.project=o.project WHERE s.project IS NULL OR m.file_id IS NULL",
    "file_exclusions": "SELECT count(*) FROM v_assets WHERE review_path IS NOT NULL AND disposition NOT IN ('screened','annotation')",
    "disjoint_real_and_virtual": "SELECT count(*) FROM v_assets WHERE source_state='partial' AND review_path IS NOT NULL",
    "groups": "SELECT count(*) FROM overlap_pairs o JOIN split_guard a ON o.project_a=a.project JOIN split_guard b ON o.project_b=b.project WHERE o.level IN ('shared_record','linked_source') AND a.block_id!=b.block_id",
}
errors = {k: rowcount(sql) for k, sql in test.items()}
for row in db.execute(
    "select relative_path,sha256 from corrections where relative_path IS NOT NULL"
):
    with (R / row[0]).open("rb") as f:
        assert hashlib.file_digest(f, "sha256").hexdigest() == row[1]
assert results["oral_assay_links"] == rowcount("select count(*) from v_oral_assays")
assert results["oral_cite_links"] == rowcount("select count(*) from v_oral_cite")
assert results["probes"] == results["manifest"] == results["file_index"]
assert results["project_qc"] == results["studies"] == results["split_guard"]
assert (
    results["paired_visits"]
    == results["pilot_column_qc"]
    == rowcount("select count(*) from v_pilot_qc")
    == sum(x[0] for x in db.execute("select n_samples from paired_counts"))
)
assert rowcount("select count(*) from v_disease_summary") == 60
assert not any(errors.values()), errors
db.execute("ANALYZE")
db.commit()
integrity = rowcount("PRAGMA integrity_check")
assert integrity == "ok"
checks = {
    "built_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
    "tables": results,
    "inconsistencies": errors,
    "sqlite_integrity_check": integrity,
}
print(checks["inconsistencies"], integrity)
(R / "logs" / "audit.json").write_text(json.dumps(checks, ensure_ascii=False, indent=2))
db.close()
os.replace(temp, R / "source_registry.sqlite")
