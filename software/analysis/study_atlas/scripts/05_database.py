"""Aggregate-only evidence snapshot, indexed for local retrieval."""

import sqlite3, os, csv, gzip, tempfile, json
from pathlib import Path

base = Path(__file__).resolve().parents[1]
os.chdir(base)
p2 = Path(os.getenv("HIMO_DISCOVERY_COHORT", base.parent / "discovery_cohort")).resolve()


def rows(p):
    with (gzip.open if str(p).endswith(".gz") else open)(p, "rt", newline="") as f:
        yield from csv.DictReader(f, delimiter="\t", quoting=csv.QUOTE_NONE)


def read(p):
    with gzip.open(p, "rt") as f:
        z = csv.reader(f, delimiter="\t", quoting=csv.QUOTE_NONE)
        next(z)
        yield from z


def loadtable(table, path):
    data = list(rows(path))
    fields = list(data[0])
    ints = "n1 n0 n_test cells1 cells0 n_up n_down donors case_input case_pass control_input control_pass case_cells control_cells eligible after_doublet kept n_genes n_found mt_genes source_rows primary lineages total_umi n_files n_contrasts n_leads projects n_tests n_BH05".split()
    reals = "mean1 mean0 p fdr effect se lo hi score q original_ra_effect new_ra_effect new_ra_fdr replaced_iut_bh".split()
    spec = [
        f'"{k}" ' + ("REAL" if k in reals else "INTEGER" if k in ints else "TEXT") for k in fields
    ]
    db.execute(f"create table {table} (" + ",".join(spec) + ")")
    db.executemany(
        f"insert into {table} values (" + ",".join("?" * len(fields)) + ")",
        ([r[k] or None for k in fields] for r in data),
    )


keys = {}


def add(
    category,
    comparison,
    project,
    dx,
    tissue,
    modality,
    unit,
    n1,
    n0,
    scale,
    role,
    file_id,
    notes,
    cell="",
    cells1=None,
    cells0=None,
):
    key = (category, comparison, dx, cell)
    if key in keys:
        return keys[key]
    rid = len(keys) + 1
    keys[key] = rid
    db.execute(
        "insert into comparison values (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)",
        (
            rid,
            category,
            comparison,
            project,
            dx,
            tissue,
            modality,
            unit,
            n1,
            n0,
            scale,
            role,
            file_id,
            notes,
            cell or None,
            cells1,
            cells0,
        ),
    )
    return rid


def insert(iterator):
    db.executemany("insert into measurement values (?,?,?,?,?,?,?,?,?)", iterator)


def build():
    db.executescript("""
 PRAGMA user_version=3;
 PRAGMA foreign_keys=ON;
 PRAGMA cache_size=-320000;
 PRAGMA temp_store=MEMORY;
 CREATE TABLE comparison(id INTEGER PRIMARY KEY,category TEXT,contrast TEXT,project TEXT,disease_id TEXT,tissue TEXT,
 modality TEXT,unit TEXT,n1 INTEGER,n0 INTEGER,scale TEXT,role TEXT,file_id TEXT,notes TEXT,lineage TEXT,cells1 INTEGER,cells0 INTEGER);
 CREATE TABLE measurement(id INTEGER REFERENCES comparison(id),feature TEXT NOT NULL,gene TEXT COLLATE NOCASE,
 effect REAL NOT NULL,se REAL,lo REAL NOT NULL,hi REAL NOT NULL,p REAL NOT NULL,fdr REAL NOT NULL,
 CHECK(p BETWEEN 0 AND 1 AND fdr BETWEEN 0 AND 1 AND lo<=effect AND effect<=hi));
 """)
    db.execute(
        "attach database ? as b", ((p2 / "HiMOHub_bulk.sqlite").as_uri() + "?mode=ro&immutable=1",)
    )
    for nm in ["diseases", "panel", "v_cross_disease", "v_scores", "control_influence"]:
        db.execute("create table " + nm + " as select * from b." + nm)
    for t, p in dict(
        sc_summary="analysis/summary",
        sc_tests="analysis/tests",
        composition="analysis/composition",
        state="analysis/state",
        cell_map="analysis/annotation_map",
        bulk_registry="bulk/registry",
        bulk_new="bulk/contrasts",
        synovium_check="bulk/ra_validation",
        sc_diseases="inventory/disease_coverage",
        sc_inventory="inventory/projects",
        multi_summary="multi/summary",
        multi_inventory="multi/inventory",
    ).items():
        loadtable(t, p + ".tsv")
    for r in list(db.execute("select * from v_scores")):
        mod = "array" if r["technology"].startswith("GPL") else "bulk_RNA"
        k = add(
            "bulk2",
            r["contrast"],
            r["project"],
            r["disease_id"],
            r["tissue"],
            mod,
            r["unit"],
            r["n1"],
            r["n0"],
            "log2_effect",
            r["role"],
            r["file_id"],
            r["model"] + " / " + r["term"],
        )
        db.execute(
            "insert into measurement select ?,feature,symbol,effect,se,lo,hi,p,fdr from b.de where contrast=?",
            (k, r["contrast"]),
        )
    db.commit()
    db.execute("DETACH DATABASE b")
    print("bulk 2", flush=True)
    code = {}
    for r in rows("bulk/contrasts.tsv"):
        code[r["contrast"]] = add(
            "bulk3",
            r["contrast"],
            r["project"],
            r["disease_id"],
            r["tissue"],
            "array" if r["assay"] == "array" else "bulk_RNA",
            r["unit"],
            r["n1"],
            r["n0"],
            "log2_effect",
            r["role"],
            r["file_id"],
            r["group1"] + " vs " + r["group0"] + " / " + r["notes"] + " / " + r["block_id"],
        )
    insert((code[a], b, g or None, *x[:6]) for a, b, g, *x in read("bulk/evidence.tsv.gz"))
    print("bulk 3", flush=True)
    summary = {r["job"]: r for r in rows("analysis/summary.tsv")}
    for r in rows("analysis/tests.tsv"):
        if r["status"] != "ok":
            continue
        name = r["job"]
        j = name.removesuffix("_v3").removesuffix("_depth")
        m = summary[j]
        role = (
            "sensitivity" if name != j else "comorbidity" if j == "ASCVD_cortex" else "exploratory"
        )
        code[name, r["lineage"]] = add(
            "single",
            name,
            m["source"],
            m["disease_id"],
            m["tissue"],
            "snRNA" if m["suspension"] == "nucleus" else "scRNA",
            "donor",
            r["n1"],
            r["n0"],
            "log2_pseudobulk_effect",
            role,
            m["file_id"],
            m["case_label"] + " vs normal / " + m["selection"] + " / " + r["adjust"],
            r["lineage"],
            r["cells1"],
            r["cells0"],
        )
    for path in sorted(Path("analysis").glob("*/*_evidence.tsv.gz")):
        insert((code[a, b], f, g or None, *x[:6]) for a, b, f, g, *x in read(path))
    print("single", flush=True)

    def multi():
        for (
            g,
            f,
            m,
            pr,
            dx,
            d,
            ti,
            label,
            u,
            n1,
            n0,
            ef,
            se,
            lo,
            hi,
            p,
            q,
            scale,
            role,
            fid,
        ) in read("multi/evidence.tsv.gz"):
            k = add("multi", label, pr, dx, ti, m, u, n1, n0, scale, role, fid, d)
            yield k, f, g or None, ef, se or None, lo, hi, p, q

    insert(multi())
    print("multi", flush=True)
    db.executescript("""
 CREATE INDEX gene_idx ON measurement(gene,id);
 CREATE INDEX study_idx ON measurement(id);
 CREATE INDEX cmp_idx ON comparison(disease_id,modality);
 CREATE VIEW evidence AS SELECT e.gene,e.feature,c.*,d.disease AS disease_name,
    e.effect,e.se,e.lo,e.hi,e.p,e.fdr FROM measurement e JOIN comparison c USING(id)
    LEFT JOIN diseases d ON c.disease_id=d.disease_id;
 CREATE VIEW bulk_scores AS
 SELECT contrast,project,disease_id,tissue,role,unit,n1,n0,estimate AS effect,se,lo,hi,p,q_family AS fdr,n_found,file_id,'discovery_cohort' AS model_batch FROM v_scores
 UNION ALL SELECT contrast,project,disease_id,tissue,role,unit,n1,n0,score,se,lo,hi,p,q,n_panel,file_id,'study_atlas' FROM bulk_new;
 ANALYZE main;
 """)
    db.commit()
    assert not db.execute("pragma foreign_key_check").fetchall()
    counts = {
        r[0]: r[1]
        for r in db.execute(
            "select category,count(*) from measurement join comparison using(id) group by 1"
        )
    }
    assert counts == dict(bulk2=634596, bulk3=1282514, single=986526, multi=543752), counts
    assert db.execute("select count(*) from bulk_scores").fetchone()[0] == 105
    assert (
        db.execute(
            "select count(*) from comparison where id not in (select distinct id from measurement)"
        ).fetchone()[0]
        == 0
    )
    assert db.execute("pragma integrity_check").fetchone()[0] == "ok"
    return dict(
        rows=counts,
        total=sum(counts.values()),
        comparison_keys=len(keys),
        integrity="ok",
        status="PASS",
    )


if __name__ == "__main__":
    assert __debug__
    with tempfile.TemporaryDirectory(dir=base) as tmp:
        dest = Path(tmp) / "HiMOHub_atlas.sqlite"
        db = sqlite3.connect(dest, uri=True)
        db.row_factory = sqlite3.Row
        try:
            ans = build()
        finally:
            db.close()
        dest.replace(base / dest.name)
    Path("logs/db_audit.json").write_text(json.dumps(ans, indent=2) + "\n")
    print(ans)
