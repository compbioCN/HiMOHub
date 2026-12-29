from core import *

tab("coord", "coordinates.tsv", True)
run("""create or replace table symbols as
with obs as(select ensembl,gene from q union all select ensembl,gene from o union all select ensembl,gene from clumps),
 obs1 as(select ensembl,min(gene) as obs_gene,count(distinct gene) as nobs from obs group by 1),
 ref1 as(select EnsemblGeneID as ensembl,min(Symbol) as ref_gene,count(distinct Symbol) as nref from ref where EnsemblGeneID like 'ENSG%' group by 1)
 select ensembl, obs_gene,ref_gene,nobs,ifnull(nref,0) nref,
 case when nref=1 then ref_gene when nref is null and nobs=1 then obs_gene else NULL end gene,
 case when nref>1 then 'multiple_ref_symbols' when nref=1 and obs_gene is null then 'rescued_reference'
 when nref=1 and obs_gene!=ref_gene then 'renamed_reference' when nref=1 then 'reference'
 when nobs=1 then 'prior_only' else 'unmapped' end map_status
 from obs1 left join ref1 using(ensembl)""")
dump("select map_status,count(*) from symbols group by 1")
export("select * from symbols order by ensembl", "mapping.tsv.gz")
run("""create or replace table x as
select q.archive,q.number,q.kind,q.ensembl,q.variant,q.effect,q.se,q.nominal,q.p_model,q.adjusted,q.rank,c.context,c.term,c.cluster,c.tissue_code,
 case when c.cell_class is null then c.cluster else c.cell_class end cell_class,c.cell_label,s.gene
 from q join ctx c using(archive,number,kind) join symbols s using(ensembl)""")
assert one("select count(*) from x")[0] == 6578750
assert (
    one(
        "select count(*) from (select archive,number,count(*)n,count(*)filter(adjusted<.05) m from x group by 1,2) q join idx using(archive,number) where q.n!=idx.records or (idx.q05 is not null and q.m!=idx.q05)"
    )[0]
    == 0
)
run("""create or replace table qpass as select * from x where adjusted<.05""")
export("select * from qpass order by ensembl,kind,context,term", "qtl_signal.tsv.gz")
export(
    "select x.* from x join coord c using(gene) where c.panel104='1' or c.renal12='1' order by gene,kind,context,term,rank",
    "panel_qtl.tsv.gz",
)
run("""create or replace table xlead as select x.ensembl,x.kind,x.context,x.term,x.variant,x.effect,x.se,x.adjusted,x.nominal,x.number,
 y.n verified_n,y.p_bonf_gene,y.p lead_recheck_p
 from x left join (
 select l.ensembl,l.variant,l.n,l.p,l.p_bonf_gene,li.context,li.term,li.archive
 from lead l join li using(archive,number)
 )y on y.ensembl=x.ensembl and y.context=x.context and y.term=x.term and y.variant=x.variant and y.archive=x.archive
 where x.kind!='independent'""")
dump("select kind,count(*),count(verified_n) from xlead group by 1")
assert one("select count(*),count(verified_n) from xlead") == (3048698 + 3135321, 778605)
sql = """create or replace table links as
with u as (
select pp.model,phenotype_id as ensembl, gwas_trait as trait,
 case gwas_trait when 'CD' then '02.01' when 'UC' then '02.02' else '' end disease_id,
 case pp.model when 'main' then condition_name else split_part(condition_name,'__',1)||'__'||split_part(condition_name,'__',2)end context,
 case pp.model when 'main' then 'base' else split_part(condition_name,'__',3)end as term,
 nsnps,"PP.H0.abf" h0,"PP.H1.abf" h1,"PP.H2.abf" h2,"PP.H3.abf" h3,"PP.H4.abf" h4,
 qtl_pval qtl_p,gwas_pval gwas_p,replace(qtl_lead,'_',':') qtl_lead,replace(gwas_lead,'_',':') gwas_lead, replace(snp_id,'_',':') author_snp,
 condition_name
 from pp)
select s.gene,u.ensembl,u.model,u.trait,u.disease_id,u.context,u.term,c.tissue_code,c.cluster,ifnull(c.cell_class,c.cluster)cell_class,c.cell_label,
 u.nsnps,u.h0,u.h1,u.h2,u.h3,u.h4,u.qtl_p,u.gwas_p,u.qtl_lead,u.gwas_lead,u.author_snp,
 x.variant eqtl_summary_lead,x.adjusted eqtl_adjusted,x.number eqtl_source_number,
 case when u.qtl_lead=x.variant then x.effect end eqtl_effect,
 case when u.qtl_lead=x.variant then x.se end eqtl_se,
 case when u.qtl_lead=x.variant then x.verified_n end checked_variants,
 case when u.qtl_lead=x.variant then x.p_bonf_gene end checked_bonf,
 k.clump, cast(u.qtl_lead=u.gwas_lead as int) same_lead,cast(u.qtl_lead=x.variant as int) summary_matches,
 cast(u.h4>=.8 as int) pp80,cast(u.h4>=.9 as int) pp90,
 cast(u.h4>=.8 and u.qtl_lead=x.variant and x.adjusted<.05 and u.gwas_p<5e-8 as int) strict_support,
 abs(u.h4-o.h4)+abs(u.h3-o.h3) diff_old,
 abs(u.h0+u.h1+u.h2+u.h3+u.h4-1) sum_error
from u join symbols s on u.ensembl=s.ensembl
join o on u.condition_name=o.condition and u.ensembl=o.ensembl and u.trait=o.trait and u.model=o.model
left join ctx c on u.context=c.context and u.term=c.term and c.kind=case u.model when 'main' then 'qval' else 'top'end
left join xlead x on x.ensembl=u.ensembl and x.context=u.context and x.term=u.term
left join clumps k on k.ensembl=u.ensembl and k.variant=u.qtl_lead
"""
run(sql)
dump(
    "select model,count(*),count(eqtl_summary_lead),sum(summary_matches),sum(pp80),sum(pp90),sum(strict_support),max(diff_old),max(sum_error) from links group by 1"
)
n, err, diff = one("select count(*),max(sum_error),max(diff_old)from links")
assert n == 905925 and err < 1e-5 and diff < 1e-8
export(
    "select * exclude(sum_error,diff_old) from links order by ensembl,model,trait,h4 desc,context,term",
    "coloc.tsv.gz",
)
export(
    "select * exclude(sum_error,diff_old) from links where h4>=.8 order by gene,trait,h4 desc",
    "coloc80.tsv.gz",
)
export(
    """select model,trait,count(*) tests,count(distinct ensembl) distinct_genes,count(eqtl_summary_lead) paired_qtl,sum(summary_matches) exact_qtl,
 sum(pp80) pp80,sum(pp90)pp90,count(distinct ensembl)filter(pp80=1) genes80,
 sum(strict_support) strict_support,count(distinct ensembl)filter(strict_support=1) strict_genes,
 count(*)filter(pp80=1 and same_lead=1) pp80_same_lead,count(*)filter(pp80=1 and checked_variants is not null) pp80_checked, max(sum_error) err_sum_pp,max(diff_old) h3h4_old_maxdiff
 from links group by 1,2 order by 1,2""",
    "coloc_qc.tsv",
)
