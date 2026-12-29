from base import *
import subprocess, re

out = "assay_comparisons.sqlite"


def batch(sql):
    subprocess.run(
        ["sqlite3", "-bail", out],
        input=""".bail on
.mode tabs
PRAGMA journal_mode=OFF;
PRAGMA synchronous=OFF;
PRAGMA temp_store=MEMORY;
PRAGMA cache_size=-512000;
"""
        + sql,
        text=True,
        check=True,
    )


def imp(fn, t):
    assert re.match(r"^[a-zA-Z0-9._/-]+$", fn)
    return (
        '\n.import --skip 1 "' + ("|gzip -dc " + fn if fn.endswith(".gz") else fn) + '" ' + t + "\n"
    )


def genetic():
    batch(
        """
 CREATE TABLE qtl_index(archive TEXT, number INTEGER,context TEXT,term TEXT,kind TEXT,status TEXT,records INTEGER,genes INTEGER,q05 INTEGER,panel INTEGER,sha256 TEXT,PRIMARY KEY(archive,number));
 CREATE TABLE qtl(archive TEXT,number INTEGER,kind TEXT,ensembl TEXT,gene TEXT,variant TEXT,effect REAL,se REAL,nominal REAL,p_model REAL,adjusted REAL,rank INTEGER);
 CREATE TABLE lead_index(archive TEXT,number INTEGER,context TEXT,term TEXT,chromosome TEXT,status TEXT,tests INTEGER,invalid INTEGER,n_gene INTEGER,bonf_gene INTEGER, PRIMARY KEY(archive,number));
 CREATE TABLE lead(archive TEXT,number INTEGER,ensembl TEXT,gene TEXT,variant TEXT,n INTEGER,p REAL,effect REAL,se REAL,p_bonf_gene REAL);
 """
        + "".join(
            imp("genetics/" + fn, t)
            for fn, t in [
                ("source_index.tsv", "qtl_index"),
                ("qtl.tsv.gz", "qtl"),
                ("lead_index.tsv", "lead_index"),
                ("lead.tsv.gz", "lead"),
            ]
        )
        + """
 CREATE INDEX iq1 ON qtl(gene);
 CREATE INDEX iq2 ON qtl(ensembl);
 CREATE INDEX il ON lead(ensembl);
 CREATE VIEW genetic_evidence AS SELECT q.ensembl,q.gene,q.variant,q.archive,q.number,i.context,i.term,q.kind,q.effect,q.se,q.nominal,q.p_model,nullif(q.adjusted,'') as adjusted,nullif(q.rank,'') as rank FROM qtl q JOIN qtl_index i USING(archive,number);
 """
    )
    c = db(Path(out))
    assert c.execute("select count(*) from qtl").fetchone()[0] == sum(
        int(r["records"]) for r in rows("genetics/source_index.tsv")
    )
    assert (
        c.execute(
            "select count(*) from qtl where typeof(nominal)!='real' or nominal<0 or nominal>1 or (adjusted<>'' and (typeof(adjusted)!='real' or adjusted<0 or adjusted>1))"
        ).fetchone()[0]
        == 0
    )
    print("qtl_done", flush=True)


def meth(part):
    sql = ""
    if part == "methyl":
        sql = """CREATE TABLE probe(probe TEXT PRIMARY KEY,chr37 TEXT,pos37 INTEGER,symbol TEXT,region TEXT,island TEXT);
  CREATE TABLE methyl_test(comparison TEXT,probe TEXT,effect REAL,se REAL,p REAL,fdr REAL);
  CREATE TABLE map_gene(gene TEXT,probe TEXT);
  CREATE TEMP TABLE tmp(probe TEXT,effect REAL,se REAL,p REAL,fdr REAL);
""" + imp("methyl/autosome.tsv", "probe")
        write(
            "methyl/probe_gene.tsv.gz",
            (
                dict(gene=s, probe=r["probe"])
                for r in rows("methyl/autosome.tsv")
                for s in r["symbol"].split("|")
                if s
            ),
        )
        sql += (
            imp("methyl/probe_gene.tsv.gz", "map_gene") + "CREATE INDEX map1 ON map_gene(gene);\n"
        )
    else:
        sql = "CREATE TEMP TABLE tmp(probe TEXT,effect REAL,se REAL,p REAL,fdr REAL);\n"
    sel = list(
        rows("report/more_methyl_snapshot.tsv" if part == "more_methyl" else part + "/summary.tsv")
    )
    for row in sel:
        k = row["contrast"]
        sql += (
            imp(part + "/models/" + k + ".tsv.gz", "tmp")
            + f"INSERT INTO methyl_test SELECT '{k}',* FROM tmp;DELETE FROM tmp;\n"
        )
    if part == "more_methyl":
        sql += "CREATE INDEX im1 ON methyl_test(probe);\n"
    batch(sql)
    print(part, len(sel), flush=True)


if __name__ == "__main__":
    for arg in sys.argv[1:]:
        if arg == "genetic":
            genetic()
        elif arg in ("methyl", "more_methyl"):
            meth(arg)
