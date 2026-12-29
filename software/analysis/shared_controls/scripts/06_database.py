"""Append batch 2 to a fresh copy of the validated batch 1 snapshot."""

from atlasio import *
import tempfile, shutil
from collections import Counter


def append(table, path, replace=False):
    inp = iter(rows(path))
    r = next(inp)
    cols = {row[1] for row in db.execute("pragma table_info(" + table + ")")}
    assert cols == set(r), (table, cols ^ set(r))
    if replace:
        db.execute("delete from " + table)
    put = (
        "insert into "
        + table
        + " ("
        + ",".join('"' + x + '"' for x in r)
        + ") values ("
        + ",".join("?" * len(r))
        + ")"
    )

    def vals(it):
        return ([z[k] if z[k] != "" else None for k in r] for z in it)

    db.executemany(put, vals([r]))
    db.executemany(put, vals(inp))


def table(name, path, floats=(), ints=()):
    first = next(rows(path))
    db.execute(
        "create table "
        + name
        + " ("
        + ",".join(
            '"' + x + '" ' + ("REAL" if x in floats else "INTEGER" if x in ints else "TEXT")
            for x in first
        )
        + ")"
    )
    append(name, path)


def read(path):
    with gzip.open(path, "rt") as f:
        it = csv.reader(f, delimiter="\t", quoting=csv.QUOTE_NONE)
        next(it)
        yield from it


def add(
    cat,
    contrast,
    project,
    dx,
    tissue,
    mode,
    unit,
    n,
    m,
    scale,
    role,
    fid,
    notes,
    lineage=None,
    k1=None,
    k0=None,
):
    k = (cat, contrast, lineage)
    if k in idx:
        assert sources[k] == project, (k, project)
        return idx[k]
    cur = db.execute(
        "INSERT INTO comparison VALUES(NULL," + ",".join("?" * 16) + ")",
        (
            cat,
            contrast,
            project,
            dx,
            tissue,
            mode,
            unit,
            n,
            m,
            scale,
            role,
            fid,
            notes,
            lineage,
            k1,
            k0,
        ),
    )
    idx[k] = cur.lastrowid
    sources[k] = project
    return idx[k]


def batch():
    for r in rows("bulk/contrasts.tsv"):
        code[r["contrast"]] = add(
            "bulk3b",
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
            " / ".join(
                [r["group1"] + " vs " + r["group0"], r["covariates"], r["notes"], r["block_id"]]
            ),
        )
    insert((code[a], b, g or None, *x[:6]) for a, b, g, *x in read("bulk/evidence.tsv.gz"))
    print("bulk ready", flush=True)
    summary = {x["job"]: x for x in rows("analysis/summary.tsv")}
    for t in rows("analysis/tests.tsv"):
        if t["status"] != "ok":
            continue
        j = t["job"]
        r = summary[j]
        u = role(j)
        notes = " / ".join([r["case_label"], r["selection"], t["adjust"]])
        if j in (
            "Park_cortex",
            "ADem_cortex",
            "CD_ibdverse",
            "CD_LP",
            "CD_EP",
            "CD_stroma",
            "Emp_nonimmune",
            "Emp_immune",
        ):
            notes += " / vs normal"
        if j in ("COPD_lung_geo", "IPF_lung_geo", "CD_monocytes", "UC_monocytes"):
            notes += " / control donors shared"
        if u == "mixed_only":
            notes += " / pooled captured cells within donor, no cell-type inference"
        if j == "AD_paired":
            notes += " / lesions reused from AD_skin"
        if j == "CD_activity":
            notes += " / inflamed group reused from CD_ibdverse"
        if r["source"].startswith("GEO/") and (Path("geo/analysis") / j / "inputs.tsv").exists():
            notes += " / input file index in geo/analysis/" + j + "/inputs.tsv"
        code[j, t["lineage"]] = add(
            "single",
            j,
            r["source"],
            r["disease_id"],
            r["tissue"],
            "snRNA" if r["suspension"] == "nucleus" else "scRNA",
            "donor_pair" if u == "paired" else "donor",
            t["n1"],
            t["n0"],
            "log2_pseudobulk_effect",
            u,
            r["file_id"],
            notes,
            t["lineage"],
            t["cells1"],
            t["cells0"],
        )
    for p in sorted(Path("analysis").glob("*/main_evidence.tsv.gz")):
        insert((code[a, b], f, g or None, *x[:6]) for a, b, f, g, *x in read(p))
    print("single ready", flush=True)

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
            grade,
            fid,
        ) in read("multi/evidence.tsv.gz"):
            k = add("multi", label, pr, dx, ti, m, u, n1, n0, scale, grade, fid, d + " / " + label)
            yield k, f, g or None, ef, se or None, lo, hi, p, q

    insert(multi())


def insert(x):
    db.executemany("INSERT INTO measurement VALUES (?,?,?,?,?,?,?,?,?)", x)


def build():
    db.executescript("""PRAGMA foreign_keys=ON; PRAGMA cache_size=-450000; PRAGMA temp_store=MEMORY;
 PRAGMA user_version=4; DROP INDEX gene_idx; DROP INDEX study_idx;
 CREATE TABLE batch_key (id INTEGER PRIMARY KEY REFERENCES comparison(id), batch TEXT);
 INSERT INTO batch_key SELECT id, CASE WHEN category='bulk2' THEN 'discovery_cohort' ELSE 'initial_atlas' END FROM comparison;
 CREATE TABLE bulk_b2 AS SELECT * FROM bulk_new WHERE 0;
 DROP VIEW bulk_scores;
 CREATE VIEW bulk_scores AS
 SELECT contrast,project,disease_id,tissue,role,unit,n1,n0,estimate AS effect,se,lo,hi,p,q_family AS fdr,n_found,file_id,'discovery_cohort' AS model_batch FROM v_scores
 UNION ALL SELECT contrast,project,disease_id,tissue,role,unit,n1,n0,score,se,lo,hi,p,q,n_panel,file_id,'initial_atlas' FROM bulk_new
 UNION ALL SELECT contrast,project,disease_id,tissue,role,unit,n1,n0,score,se,lo,hi,p,q,n_panel,file_id,'shared_controls' FROM bulk_b2;
 """)
    for t, f in [
        ("bulk_b2", "bulk/contrasts"),
        ("bulk_registry", "bulk/registry"),
        ("multi_summary", "multi/summary"),
        ("sc_summary", "analysis/summary"),
        ("sc_tests", "analysis/tests"),
        ("composition", "analysis/composition"),
        ("state", "analysis/state"),
    ]:
        append(t, f + ".tsv", t == "bulk_registry")
    table(
        "b2_design",
        "analysis/design.tsv",
        (),
        [
            "n1",
            "n0",
            "cells1",
            "cells0",
            "dedup_contribution",
            "tests",
            "gene_rows",
            "broad_proportions",
        ],
    )
    table("b2_cell_map", "analysis/annotation_map.tsv", (), ["cells"])
    table(
        "shared",
        "analysis/shared.tsv",
        ["p", "bh", "by_fdr", "holm"],
        ["direction", "n_systems", "aligned"],
    )
    table(
        "shared_detail",
        "analysis/shared_detail.tsv",
        ["effect", "se", "lo", "hi", "p", "fdr", "one_sided"],
        ["direction", "n1", "n0"],
    )
    st = "multi/saliva_concordance.tsv"
    table("saliva_screen", st, [x for x in next(rows(st)) if x != "gene"])
    tab = "bulk/paired_shared_genes.tsv"
    table(
        "paired_genes",
        tab,
        [x for x in next(rows(tab)) if x.endswith(("_p", "_bh", "_effect", "_fdr"))],
        ["direction", "discovery_cohort_panel", "discovery_cohort_five"],
    )
    batch()
    db.executemany("insert into batch_key values (?,'shared_controls')", [(x,) for x in idx.values()])
    db.executescript("""CREATE INDEX gene_idx ON measurement(gene,id);
 CREATE INDEX study_idx ON measurement(id);
 CREATE INDEX shared_by_symbol ON shared(gene COLLATE NOCASE);
 DROP VIEW evidence;
 CREATE VIEW evidence AS SELECT e.gene,e.feature,c.*,b.batch,d.disease AS disease_name,
    e.effect,e.se,e.lo,e.hi,e.p,e.fdr FROM measurement e JOIN comparison c USING(id)
    JOIN batch_key b USING(id) LEFT JOIN diseases d ON c.disease_id=d.disease_id;
 ANALYZE;""")
    assert not db.execute("pragma foreign_key_check").fetchall()
    assert db.execute("pragma integrity_check").fetchone()[0] == "ok"
    assert db.execute("select count(*) from bulk_scores").fetchone()[0] == 169
    assert not db.execute(
        "select id from comparison except select distinct id from measurement"
    ).fetchall()
    num = dict(
        db.execute(
            "select category,count(*) from measurement join comparison using(id) join batch_key using(id) where batch='shared_controls' group by 1"
        )
    )
    assert num["bulk3b"] == sum(int(r["n_test"]) for r in rows("bulk/contrasts.tsv"))
    assert num["multi"] == sum(int(r["n_tests"]) for r in rows("multi/summary.tsv"))
    assert num["single"] == sum(int(r["n_test"]) for r in rows("analysis/tests.tsv"))
    assert db.execute("select count(*) from measurement").fetchone()[0] == 3447388 + sum(
        num.values()
    )
    assert db.execute("select count(distinct project) from bulk_scores").fetchone()[0] == 105
    assert not db.execute("select job from sc_summary group by job having count(*)>1").fetchall()
    return dict(
        status="PASS",
        added=num,
        count=sum(num.values()),
        all_rows=sum(num.values()) + 3447388,
        added_keys=len(idx),
        keys=db.execute("select count(*) from comparison").fetchone()[0],
        snapshot="shared_controls",
    )


if __name__ == "__main__":
    assert __debug__
    idx = {}
    sources = {}
    code = {}
    with tempfile.TemporaryDirectory(dir=ROOT) as wd:
        dest = Path(wd) / "HiMOHub_atlas.sqlite"
        shutil.copyfile(P3 / dest.name, dest)
        db = sqlite3.connect(dest)
        try:
            out = build()
        finally:
            db.close()
        dest.replace(ROOT / dest.name)
    js("logs/db.json", out)
