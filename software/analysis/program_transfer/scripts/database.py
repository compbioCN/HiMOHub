from base import *
import sqlite3


def ident(s):
    return '"' + s.replace('"', '""') + '"'


def ingest(c, f):
    name = f.parent.name + "_" + f.name.split(".")[0]
    with (gzip.open if f.suffix == ".gz" else open)(f, "rt", newline="") as stream:
        rd = csv.reader(stream, delimiter="\t")
        keys = next(rd)
        assert len(set(k.lower() for k in keys)) == len(keys), (name, keys)
        txt = set(
            "idx id module person source sample site unit donor project tissue accession contrast dataset cohort variant group chromosome patient program symbol marker value_label agebin factor_name gel lineage case name label probe author gene block sex file group1 group0 design patient_hash".split()
        )
        typ = [
            "TEXT"
            if k.lower() in txt or k.lower().endswith(("_id", "hash", "_code"))
            else "NUMERIC"
            for k in keys
        ]
        c.execute(
            "CREATE TABLE "
            + ident(name)
            + " ("
            + ",".join(ident(k) + " " + t for k, t in zip(keys, typ))
            + ")"
        )

        def it():
            for row in rd:
                assert len(row) == len(keys), (f, len(row), len(keys))
                yield [v if v != "" else None for v in row]

        c.executemany(
            "INSERT INTO " + ident(name) + " VALUES (" + ",".join("?" * len(keys)) + ")", it()
        )
        n = c.execute("SELECT COUNT(*) FROM " + ident(name)).fetchone()[0]
        for k in (
            "program",
            "id",
            "gene",
            "symbol",
            "pair",
            "contrast",
            "source",
            "disease_id",
            "donor",
        ):
            if k in keys and n > 120:
                c.execute(
                    "CREATE INDEX "
                    + ident(name + "_" + k + "_idx")
                    + " ON "
                    + ident(name)
                    + "("
                    + ident(k)
                    + ")"
                )
        c.execute("INSERT INTO catalog VALUES (?,?,?,?)", (name, str(f), n, sha(f)))
        return dict(table_name=name, path=str(f), n=n, sha256=sha(f))


db = here / "program_transfer.sqlite"
tmp = db.with_suffix(".building")
assert not tmp.exists(), tmp
c = sqlite3.connect(tmp)
c.execute("CREATE TABLE catalog(table_name TEXT PRIMARY KEY,path TEXT,n INTEGER,sha256 TEXT)")
meta = []
for sub in ["atlas", "reference", "skin", "epithelium", "report"]:
    for f in sorted(Path(sub).glob("*.tsv*")):
        if sub != "report" or f.name == "independent_R.tsv":
            meta.append(ingest(c, f))
c.execute(
    "CREATE VIEW v_model AS SELECT * FROM reference_sc_models UNION ALL SELECT * FROM reference_sc_secondary_models"
)
c.execute("""CREATE VIEW v_effect AS SELECT e.*,m.project,m.reference_label,m.caveat,a.flag,r.q AS cross_organ_q
FROM atlas_effects e JOIN v_model m USING(id) JOIN atlas_annotations a USING(program) JOIN atlas_recurrence r USING(program)""")
c.execute(
    "CREATE TABLE top_genes(program TEXT,gene TEXT,position INTEGER,layer TEXT,PRIMARY KEY(program,gene))"
)
c.execute(
    "INSERT INTO top_genes SELECT program,gene,position,'atlas' FROM atlas_loadings WHERE position<=30"
)
for r in read("skin/programs.tsv"):
    for i, k in enumerate(r["panel"].split(",")):
        c.execute("INSERT INTO top_genes VALUES (?,?,?,?)", (r["program"], k, i + 1, "skin"))
c.execute("CREATE INDEX topgenes_idx ON top_genes(gene)")
assert c.execute("SELECT COUNT(*) FROM v_effect").fetchone()[0] == 577
assert c.execute("PRAGMA integrity_check").fetchone()[0] == "ok"
c.commit()
c.close()
os.replace(tmp, db)
save("report/catalog.tsv", meta)
print(len(meta), sum(x["n"] for x in meta), db.stat().st_size)
