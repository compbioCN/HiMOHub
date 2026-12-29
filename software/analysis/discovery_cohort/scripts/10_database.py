"""Build the local aggregate evidence index from discovery tables. Run from any directory."""

from pathlib import Path
import csv, gzip, json, os, sqlite3, tempfile
import numpy as np
from scipy.stats import false_discovery_control

root = Path(__file__).resolve().parents[1]
os.chdir(root)
reg = Path(
    os.getenv("HIMO_REGISTRY", root.parent / "source_registry/source_registry.sqlite")
).resolve()
audit = {}


def check(value, label):
    if not value:
        raise ValueError(label)


def read(path):
    with (gzip.open if str(path).endswith(".gz") else open)(path, "rt", newline="") as f:
        r = csv.reader(
            f,
            delimiter="\t",
            quoting=csv.QUOTE_MINIMAL if "intake/" in str(path) else csv.QUOTE_NONE,
        )
        names = next(r)
        rows = [tuple(x or None for x in line) for line in r]
        check(all(len(i) == len(names) for i in rows), str(path))
        return names, rows


ints = set(
    "eligible original_candidate original_direction original_iut direction candidate n1 n0 n week flags mapped source_columns selected_columns available common_n global_flags within_flags case_gsm healthy_label_gsm linked_case linked_healthy".split()
)
numeric = set(
    "min_iut_q max_iut_q original_iut_q weight proportion iut_bh iut_p min_abs max_study_bh p fdr q q_family lo hi rho se estimate effect mean median min_correlation median_correlation min_rho median_rho".split()
)


def kind(x):
    if x.startswith("n_") or x in ints:
        return "INTEGER"
    if x in numeric or x.endswith(
        ("_effect", "_se", "_lo", "_hi", "_t", "_df", "_p", "_fdr", "_avg_expr")
    ):
        return "REAL"
    return "TEXT"


def ingest(db, name, path, key=None):
    names, rows = read(path)
    check(all(x.replace("_", "").isalnum() for x in names), path)
    cols = [f'"{k}" {kind(k)}' for k in names]
    if key:
        cols.append(f"PRIMARY KEY ({key})")
    db.execute(f'CREATE TABLE "{name}" (' + ", ".join(cols) + ")")
    db.executemany(f'INSERT INTO "{name}" VALUES (' + ",".join("?" * len(names)) + ")", rows)
    audit[name] = len(rows)


def build(db):
    db.execute("PRAGMA foreign_keys=ON")
    db.execute("PRAGMA user_version=1")
    db.execute("CREATE TABLE diseases(disease_id TEXT PRIMARY KEY, system TEXT, disease TEXT)")
    with sqlite3.connect(reg.as_uri() + "?mode=ro&immutable=1", uri=True) as src:
        db.executemany(
            "INSERT INTO diseases VALUES(?,?,?)",
            src.execute("SELECT disease_id,system,disease FROM diseases"),
        )
    for table, path, key in [
        ("analyses", "design/analyses.tsv", "job"),
        ("sources", "design/sources.tsv", "file_id"),
        ("panel", "design/frozen_panel.tsv", "symbol"),
        ("bulk_projects", "intake/projects.tsv", "project"),
        ("contrast_queue", "intake/contrasts.tsv", "contrast_key"),
        ("discovery", "results/discovery_universe.tsv.gz", "symbol"),
    ]:
        ingest(db, table, path, key)
    for t, k in [
        ("contrasts", "contrast"),
        ("score_effects", "contrast"),
        ("coverage", "job"),
        ("control_influence", "job,symbol"),
        ("panel_dependence", "contrast,omitted"),
        ("reselected_panels", "omitted,symbol"),
        ("marker_evidence", "contrast,symbol"),
        ("normalized_check", "job"),
        ("paired_sensitivity", None),
        ("pasi_models", "job,arm"),
        ("qc_by_group", None),
        ("skin_blood_correlation", "arm,panel"),
    ]:
        ingest(db, t, "results/" + t + ".tsv", k)
    db.execute("""CREATE TABLE de(contrast TEXT REFERENCES contrasts(contrast),feature TEXT,
        symbol TEXT, effect REAL NOT NULL,se REAL NOT NULL,lo REAL NOT NULL,hi REAL NOT NULL,
        t REAL,df REAL,p REAL NOT NULL,fdr REAL NOT NULL,avg_expr REAL,
        PRIMARY KEY(contrast,feature), CHECK(lo<=effect AND effect<=hi AND se>=0),
        CHECK(p BETWEEN 0 AND 1 AND fdr BETWEEN 0 AND 1)) WITHOUT ROWID""")
    maxdiff = 0
    for cid, j, k, count, mapped, up, dn, ne in db.execute(
        "SELECT contrast,job,term,n_test,mapped,n_up,n_down,n_effect FROM contrasts"
    ):
        fields, rows = read(f"results/{j}/{k}.tsv.gz")
        check(fields == "feature symbol effect se lo hi t df p fdr avg_expr".split(), cid)
        db.executemany("INSERT INTO de VALUES(?,?,?,?,?,?,?,?,?,?,?,?)", ((cid, *r) for r in rows))
        obs = db.execute(
            """SELECT count(*),count(symbol),sum(fdr<0.05 AND effect>0),
            sum(fdr<0.05 AND effect<0),sum(fdr<0.05 AND abs(effect)>=0.5) FROM de WHERE contrast=?""",
            (cid,),
        ).fetchone()
        check(obs == (count, mapped, up, dn, ne), (cid, obs))
        p, q = np.array([r[8:10] for r in rows], float).T
        maxdiff = max(maxdiff, float(np.max(np.abs(false_discovery_control(p) - q))))
    audit["BH_max_error"] = maxdiff
    check(maxdiff < 1e-10, "DE FDR mismatch")
    db.executescript("""
    CREATE UNIQUE INDEX de_unique_gene ON de(symbol,contrast) WHERE symbol IS NOT NULL;
    CREATE INDEX de_gene ON de(symbol COLLATE NOCASE,contrast);
    CREATE INDEX de_fdr ON de(contrast,fdr);
    CREATE INDEX analyses_project ON analyses(project);
    CREATE INDEX contrast_job ON contrasts(job);
    CREATE INDEX queue_project ON contrast_queue(project);
    CREATE INDEX discovery_gene ON discovery(symbol COLLATE NOCASE);
    CREATE VIEW v_scores AS
      SELECT s.contrast,a.project,d.disease_id AS disease_id,d.disease AS disease_name,d.system,
        a.tissue,a.technology,a.role,a.unit,a.job,c.model,s.term,s.family,s.n1,s.n0,s.n_fit,
        c.n_fit_columns,c.n_model_units,s.estimate,s.se,s.lo,s.hi,s.p,s.q_family,
        v.n_found,v.n_panel,c.n_test,c.mapped,c.n_up,c.n_down,c.flags,a.file_id,a.filename,b.sha256
      FROM score_effects s JOIN analyses a USING(job) JOIN contrasts c USING(contrast,job,term)
      JOIN diseases d ON d.disease_id=(CASE WHEN s.term='gingivitis_control' THEN '08.02' ELSE a.disease END) JOIN coverage v ON v.job=a.job JOIN sources b USING(file_id);
    CREATE VIEW v_gene_evidence AS
      SELECT e.symbol,e.feature,e.contrast,v.project,v.disease_id,v.disease_name,v.tissue,v.role,
        v.technology,v.job,v.model,v.term,v.unit,v.n1,v.n0,v.n_model_units,v.n_fit_columns,
        e.effect,e.se,e.lo,e.hi,e.p,e.fdr,e.avg_expr,p.direction AS panel_direction,
        v.file_id,v.filename,v.sha256
      FROM de e JOIN v_scores v USING(contrast) LEFT JOIN panel p ON p.symbol=e.symbol;
    CREATE VIEW v_cross_disease AS
      SELECT x.symbol,UC_colon_effect,RA_synovium_effect,PSO_lesion_effect,iut_p,iut_bh,
        direction,min_abs,max_study_bh,candidate,(iut_bh<0.05) AS joint_significant,
        u.n_iut_significant AS uc_loo_hits,u.n_loo AS uc_loo_runs,
        r.n_iut_significant AS ra_loo_hits,r.n_loo AS ra_loo_runs
      FROM discovery x LEFT JOIN control_influence u ON x.symbol=u.symbol AND u.job='UC_colon'
      LEFT JOIN control_influence r ON x.symbol=r.symbol AND r.job='RA_synovium';
    CREATE VIEW v_panel_evidence AS
      SELECT m.*, v.project,v.disease_name,v.tissue,v.role,v.n1,v.n0,v.unit,
        (m.effect IS NOT NULL) AS tested FROM marker_evidence m JOIN v_scores v USING(contrast);
    ANALYZE;
    """)

    def n(q):
        return db.execute("SELECT count(*) FROM " + q).fetchone()[0]

    audit.update(
        de=n("de"),
        projects=n("(SELECT DISTINCT project FROM analyses)"),
        primary_disease_count=n("(SELECT DISTINCT disease FROM analyses)"),
        comparison_disease_count=n("(SELECT DISTINCT disease_id FROM v_scores)"),
        scores_joined=n("v_scores"),
        joint=n("discovery WHERE iut_bh<0.05"),
        overlap=n("panel WHERE iut_bh<0.05"),
        up=n("panel WHERE direction=1"),
        down=n("panel WHERE direction=-1"),
        de_missing_symbol=n("de WHERE symbol IS NULL"),
        panel_missing=n("v_panel_evidence WHERE tested=0"),
    )
    check(
        audit["scores_joined"] == audit["contrasts"] == audit["score_effects"] == 34, "broken joins"
    )
    check(n("v_gene_evidence") == audit["de"] == 634596, "missing DE")
    check(n("panel WHERE abs(weight-direction/101.0)>1e-12") == 0, "weights")
    check(
        n("discovery WHERE candidate=1")
        == n("discovery JOIN panel USING(symbol) WHERE candidate=1")
        == 101,
        "panel",
    )
    check(
        (audit["up"], audit["down"], audit["joint"], audit["overlap"]) == (78, 23, 5, 3),
        "selection counts",
    )
    check(n("v_cross_disease WHERE uc_loo_runs=18 AND ra_loo_runs=7") == 103, "missing sensitivity")
    check(n("panel_dependence WHERE eligible=1") == 44, "panel dependence")
    check(
        n(
            "panel_dependence a JOIN v_scores v USING(contrast) WHERE omitted='none' AND abs(a.estimate-v.estimate)<1e-9"
        )
        == 11,
        "main effects",
    )
    check(n("marker_evidence") == 34 * 101, "panel completeness")
    check(not db.execute("PRAGMA foreign_key_check").fetchall(), "foreign keys")
    db.commit()
    audit["integrity"] = db.execute("PRAGMA integrity_check").fetchone()[0]
    check(audit["integrity"] == "ok", "integrity")
    audit["status"] = "PASS"


with tempfile.TemporaryDirectory(dir=root) as tmp:
    path = Path(tmp) / "HiMOHub_bulk.sqlite"
    db = sqlite3.connect(path)
    try:
        build(db)
    finally:
        db.close()
    path.replace(root / path.name)
Path("logs/db_audit.json").write_text(json.dumps(audit, indent=2) + "\n")
print(json.dumps(audit))
