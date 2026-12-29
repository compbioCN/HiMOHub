from base import *
import add, shutil
from add import sql, table


def stats(c, extra=False):
    def n(q):
        return c.execute(q).fetchone()[0]

    assert (
        n("PRAGMA integrity_check") == "ok" and not c.execute("pragma foreign_key_check").fetchall()
    )
    assert n("select count(*) from comparison") == n("select count(*) from batch_key")
    assert not c.execute("select id from comparison except select id from measurement").fetchone()
    assert not c.execute("select job from sc_summary group by job having count(*)>1").fetchone()
    assert not n(
        "select count(*) from measurement where typeof(p)<>'real' or typeof(effect)<>'real' or typeof(fdr)<>'real'"
    )
    assert not c.execute(
        "select contrast,lineage,category,disease_id,project from comparison group by 1,2,3,4,5 having count(*)>1"
    ).fetchone()
    count = dict(
        c.execute(
            "select category,count(*) from measurement e join comparison c using(id) join batch_key b using(id) where b.batch='study_harmonization' group by 1"
        )
    )
    exp = dict(
        methyl=sum(
            int(x["tested"]) for x in rows("methyl/summary.tsv") if x["project"] != "GSE173081"
        ),
        fine=sum(int(x["n_test"]) for x in rows("fine/tests.tsv")),
        single=sum(
            int(x["n_test"])
            for p in (["geo", "extra"] if extra else ["geo"])
            if Path(p + "/analysis/tests.tsv").exists()
            for x in rows(p + "/analysis/tests.tsv")
        ),
        multi=sum(
            int(x["n_tests"]) for p in ["multi", "multi/synovium"] for x in rows(p + "/summary.tsv")
        ),
        bulk_final=sum(int(x["n_test"]) for x in rows("bulk/contrasts.tsv")),
    )
    assert exp == count, (exp, count)
    assert n("select count(*) from measurement") == 5826862 + sum(count.values())
    assert n("select count(*) from bulk_registry") == 1131
    print(count, flush=True)
    result = dict(
        status="PASS",
        added=count,
        total=5826862 + sum(count.values()),
        keys=n("select count(*)from comparison"),
        bulk_projects=n("select count(distinct project)from bulk_scores"),
        bulk_comparisons=n("select count(*)from bulk_scores"),
        sc_diseases=n("select count(distinct disease_id)from comparison where category='single'"),
        sc_projects=n("select count(distinct project)from comparison where category='single'"),
        sc_models=n("select count(*)from comparison where category='single'"),
        sc_specified=n(
            "select count(*) from comparison where category='single'and lineage not in ('Other','All_captured','Immune_aggregate','Myeloid_mixed')"
        ),
        dx=n("select count(distinct disease_id) from comparison where length(disease_id)=5"),
        modalities=dict(c.execute("select modality,count(*)from comparison group by 1")),
    )
    Path("logs/combined.json").write_text(json.dumps(result, indent=2))
    print(result, flush=True)


def combine():
    cache = Path(os.environ["SC_CACHE"])
    file = cache / "combined.sqlite"
    assert (cache / "boot.sqlite").is_file()
    shutil.copyfile(cache / "boot.sqlite", file)
    add.connect(file)
    c = add.con
    with c:
        add.bulk()
        print("bulk ready", flush=True)
        table("program", "analysis/programs.tsv", "effect se lo hi p bh", "n1 n0 n_genes loo_sign")
        table(
            "recurrent",
            "analysis/recurrent_programs.tsv",
            "p p_bh heterogeneity_p heterogeneity_p_bh",
            "systems direction aligned fixed_members",
        )
        table(
            "transfer",
            "analysis/transfer.tsv",
            "p bh",
            "direction diseases aligned positive opposite systems",
        )
        table(
            "transfer_source",
            "analysis/transfer_detail.tsv",
            "effect se lo hi p oriented_p fdr",
            "n1 n0 direction",
        )
        table("gingival_cpg", "methyl/evidence.tsv.gz", "effect se lo hi p fdr global_bh")
        sql("delete from gingival_cpg where contrast not like 'GSE173081%'")
        for q in (
            "create index gene_idx on measurement(gene,id)",
            "create index study_idx on measurement(id)",
            "create index program_lookup on program(program,contrast)",
            "analyze",
        ):
            sql(q)
            print(q, flush=True)
    stats(c)
    c.close()


if __name__ == "__main__":
    combine()
