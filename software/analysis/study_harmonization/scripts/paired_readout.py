from base import *


def add(c):
    # A flag records both measurements; it does not test mediation.
    c.execute("""CREATE VIEW aligned_composition AS
 SELECT job,lineage,n1,n0,effect,lo,hi,p,fdr,status,'single' as category FROM composition WHERE scope='broad'
 UNION ALL SELECT job,lineage,n1,n0,effect,lo,hi,p,fdr,status,'fine' FROM fine_composition""")
    c.execute("""create table cell_readout as
 SELECT e.gene,e.id,e.disease_id,e.project,e.tissue,e.category,e.contrast,e.lineage,e.role,
 e.n1,e.n0,e.cells1,e.cells0,e.effect,e.lo,e.hi,e.fdr,a.n1 fraction_n1,a.n0 fraction_n0,a.effect fraction_pp,
 a.lo fraction_lo,a.hi fraction_hi,a.fdr fraction_fdr,
 CASE WHEN a.status IS NULL OR a.status!='ok' OR a.fdr IS NULL THEN 'fraction_unavailable'
 WHEN e.fdr<.05 AND a.fdr<.05 THEN 'both_detected'
 WHEN e.fdr<.05 THEN 'expression_detected'
 WHEN a.fdr<.05 THEN 'fraction_detected' ELSE 'neither_detected' END AS pattern
 FROM priority p join evidence e on e.gene=p.gene left join aligned_composition a
 ON e.contrast=a.job and e.lineage=a.lineage and a.category=e.category
 WHERE e.category in ('single','fine') AND e.lineage not in ('All_captured','Myeloid_mixed','Immune_aggregate','Other')""")
    c.execute("CREATE INDEX cell_readout_idx ON cell_readout(gene COLLATE NOCASE,disease_id)")
    c.execute("CREATE UNIQUE INDEX cell_readout_gene ON cell_readout(id,gene)")
    write(
        "analysis/cell_readout.tsv.gz",
        (dict(r) for r in c.execute("select * from cell_readout order by gene,disease_id,id")),
    )
    write(
        "analysis/cell_counts.tsv",
        (
            dict(r)
            for r in c.execute(
                "select gene,category,pattern,count(*)as tests,count(distinct project)as projects from cell_readout group by 1,2,3 order by 1,2,3"
            )
        ),
    )
