from common import *
import duckdb

D = duckdb.connect(
    str(work / "genetics.db"),
    config={"threads": 4, "memory_limit": "10GB", "preserve_insertion_order": False},
)
run = D.execute


def tab(name, f, allstr=False, override=""):
    run(
        f"""create or replace table {name} AS SELECT * FROM read_csv('{f}', delim='\t', header=true, quote='', sample_size=100000, nullstr='', all_varchar={"true" if allstr else "false"} {override})"""
    )


def export(query, name):
    run(
        f"""COPY ({query}) TO '{name}' (FORMAT CSV, DELIMITER '\t', HEADER, NULL '', COMPRESSION {"GZIP" if name.endswith(".gz") else "NONE"})"""
    )


def one(sql):
    return run(sql).fetchone()


def dump(sql):
    print(sql[:80], run(sql).fetchall()[:12], flush=True)


if __name__ == "__main__":
    print("DuckDB", duckdb.__version__, flush=True)
    tab("idx", a / "genetics/source_index.tsv")
    tab(
        "q",
        a / "genetics/qtl.tsv.gz",
        False,
        ",types={'gene':'VARCHAR','ensembl':'VARCHAR','nominal':'DOUBLE','effect':'DOUBLE','se':'DOUBLE','p_model':'DOUBLE','adjusted':'DOUBLE','rank':'INTEGER'}",
    )
    assert (
        one("select count(*) from q")[0]
        == cx.execute("select count(*) from qtl").fetchone()[0]
        == 6578750
    )
    print("qtl loaded", flush=True)
    tab("o", old / "genetics/coloc.tsv.gz", False, ",types={'gene':'VARCHAR','ensembl':'VARCHAR'}")
    tab("ref", r2 / "gene_reference.tsv", True)
    tab("clumps", old / "genetics/eqtl_index.tsv.gz", True)
    tab("lead", a / "genetics/lead.tsv.gz")
    tab("li", a / "genetics/lead_index.tsv")
    print("old tables loaded", flush=True)
    with (work / "pp.tsv").open("wb") as out:
        header = True
        for id0, model in [("8365ae", "main"), ("a029e1", "interaction")]:
            with zipfile.ZipFile(work / id0) as z:
                for n in z.namelist():
                    with gzip.open(z.open(n), "rb") as f:
                        h = f.readline()
                        if header:
                            out.write(b"model\t" + h)
                            header = False
                        for row in f:
                            out.write(model.encode() + b"\t" + row)
    tab("pp", work / "pp.tsv")
    print("pp", one('select count(*),min("PP.H4.abf"),max("PP.H4.abf") from pp'), flush=True)
    print(
        "ctxt",
        Counter(
            x["context"].split("__")[1].rsplit("_", 2)[0]
            for x in read(a / "genetics/source_index.tsv")
        ).most_common(4),
    )
    labels = list(csv.DictReader((work / "ef002d").open()))
    lab = {z["leiden"]: z for z in labels}
    ts = []
    for r in read(a / "genetics/source_index.tsv"):
        k, tissue, _ = r["context"].split("__")[1].rsplit("_", 2)
        tag = lab.get(k, {})
        ts.append(
            [
                r["archive"],
                r["number"],
                r["context"],
                r["term"],
                r["kind"],
                tissue,
                k,
                tag.get("Category", ""),
                tag.get("Cell type", ""),
                r["records"],
                r["q05"],
                r["sha256"],
            ]
        )
    write(
        "contexts.tsv",
        "archive number context term kind tissue_code cluster cell_class cell_label records author_q05 sha256",
        ts,
    )
    tab("ctx", "contexts.tsv")
    for t0 in ["q", "pp", "o", "ref", "li", "lead", "clumps"]:
        print(t0, run("select * from " + t0 + " limit 1").fetchone(), flush=True)
    dump("select kind,count(*),count(gene),count(distinct ensembl) from q group by 1")
    dump("select tissue_code,count(*),count(cell_label)from ctx group by 1")
    dump("select count(*),count(distinct (model,condition,ensembl,trait)) from o")
    dump("select count(*),count(distinct (model,condition_name,phenotype_id,gwas_trait)) from pp")
    dump("select count(*),count(distinct (ensembl,variant)) from clumps")
