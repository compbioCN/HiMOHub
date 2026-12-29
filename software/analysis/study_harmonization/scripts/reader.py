from base import *

c = db(ROOT / "HiMOHub_atlas.sqlite")
assert c.execute("select count(*)from traits where scan='ok'").fetchone()[0] == 956


def query(sql):
    return [list(r) for r in c.execute(sql)]


def points(table):
    data = collections.defaultdict(list)
    for g, *v in query(table):
        data[g].append(v)
    return dict(data)


d = {
    "p": {r["gene"]: dict(r) for r in c.execute("select * from priority order by gene")},
    "di": dict(c.execute("select disease_id,disease from diseases")),
    "meta": {
        r["id"]: list(r)[1:]
        for r in c.execute(
            "select id,disease_id,tissue,modality,lineage,contrast,project,unit,n1,n0,role,scale,notes,cells1,cells0 from comparison"
        )
    },
    "m": points("""select p.gene,e.id,e.feature,e.effect,e.lo,e.hi,e.fdr,a.effect,a.fdr,a.n1,a.n0
   from priority p join evidence e on e.gene=p.gene left join aligned_composition a
   on a.job=e.contrast and a.category=e.category and a.lineage=e.lineage
   order by e.disease_id,e.modality,e.project,e.id,e.feature"""),
    "ibd": points(
        "select gene,subtype,reference,discovery_n1,discovery_n0,replication_n1,replication_n0,discovery,replication,bh from ibd_check order by p"
    ),
    "cp": points(
        "select gene,probe,region,GSE173081_signal,GSE267170_beta,bh from cpg_pair order by p"
    ),
    "gw": points(
        "select a.gene,a.project,b.trait,a.chrom,a.position,a.variant,a.p_min,a.n_variant_rows,a.rows_below_5e8 from gwas a join traits b using(project) order by a.p_min"
    ),
    "co": points(
        "select gene,trait,model,cell_label,condition,snp,nsnps,h3,h4 from coloc where candidate=1 order by h4 desc"
    ),
    "tr": points(
        "select gene,disease_id,project,tissue,n1,n0,ref,effect,lo,hi,fdr from transfer_source order by disease_id"
    ),
}
assert len(d["m"]) == 107 and sum(map(len, d["ibd"].values())) == 6462
stats = {k: sum(map(len, d[k].values())) for k in ["m", "ibd", "cp", "gw", "co", "tr"]}
Path("logs/reader_data.json").write_text(json.dumps(stats, indent=2))
print(stats)
template = Path("scripts/reader.html").read_text()
Path("report/HiMOHub_证据查询.html").write_text(
    template.replace(
        "__DATA__",
        json.dumps(d, separators=(",", ":"), ensure_ascii=False, allow_nan=False).replace(
            "<", r"\u003c"
        ),
    )
)
