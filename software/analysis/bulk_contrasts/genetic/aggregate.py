from core import *

tab(
    "protein",
    "pqtl.tsv.gz",
    False,
    ",types={'gene':'VARCHAR','marker':'VARCHAR','rs':'VARCHAR','fdr':'DOUBLE'}",
)
tab(
    "gs",
    "gwas.tsv.gz",
    False,
    ",types={'gene':'VARCHAR','disease_id':'VARCHAR','chr':'VARCHAR','position':'BIGINT','p_min':'DOUBLE'}",
)
tab("ci", "cis_ibd.tsv", True)
run("""create or replace table gene_metrics as
with base as (
 select gene,count(distinct ensembl) n_ids,count(*)filter(kind='qval') base_test,count(*)filter(kind='qval' and adjusted<.05)base_q05,
 min(adjusted)filter(kind='qval') base_q_min,count(*)filter(kind='top') interaction_test,
 count(*)filter(kind='top' and adjusted<.05)interaction_q05,min(adjusted)filter(kind='top') interaction_q_min,
 count(*)filter(kind='independent') conditional_rows from x where gene is not null group by 1),
 cl as (select gene,count(*) coloc_test,max(h4) h4_max, sum(pp80) pp80, sum(pp90) pp90,sum(strict_support) strict_support,
 string_agg(distinct trait,'|' order by trait)filter(pp80=1) trait80,
 count(distinct context)filter(pp80=1) contexts80 from links where gene is not null group by 1),
 p as (select gene,count(*) protein_rows,min(fdr) pgen_fdr_min, count(*)filter(fdr<.05)pgen_q05,
 count(*)filter(p_cd is not null) ibd_s13_rows from protein where gene is not null group by 1),
 pc as (select gene,count(*) ibd_cis_index from ci where gene is not null group by 1),
 g as (select gene,count(*) windows_all,count(*)filter(source!='legacy') rescan_windows,count(*)filter(source!='legacy'and p_min<5e-8) rescan_p5e8,
 min(p_min)filter(source!='legacy') min_p_rescan,
 count(distinct (chr,position))filter(source!='legacy' and p_min<5e-8) lead_positions,
 string_agg(distinct disease_id,'|' order by disease_id)filter(source!='legacy' and p_min<5e-8) diseases_rescan from gs group by 1),
 genes as (select gene from base union select gene from cl union select gene from p union select gene from g union select gene from pc union select gene from coord)
 select gene,ifnull(panel104,'0') panel104,ifnull(renal12,'0') renal12,ifnull(n_ids,0) n_ids,ifnull(base_test,0) base_test,ifnull(base_q05,0) base_q05,base_q_min,
 ifnull(interaction_test,0)interaction_test,ifnull(interaction_q05,0)interaction_q05,interaction_q_min,
 ifnull(conditional_rows,0)conditional_rows,ifnull(coloc_test,0)coloc_test,h4_max,ifnull(pp80,0)pp80,ifnull(pp90,0)pp90,ifnull(strict_support,0)strict_support,
 trait80,ifnull(contexts80,0)contexts80,ifnull(protein_rows,0)protein_rows,pgen_fdr_min,ifnull(pgen_q05,0)pgen_q05,ifnull(ibd_s13_rows,0)ibd_s13_rows,ifnull(ibd_cis_index,0)ibd_cis_index,
 ifnull(windows_all,0)windows_all,ifnull(rescan_windows,0)rescan_windows,ifnull(rescan_p5e8,0)rescan_p5e8,min_p_rescan,ifnull(lead_positions,0)lead_positions,diseases_rescan
 from genes left join base using(gene) left join cl using(gene) left join p using(gene) left join pc using(gene) left join g using(gene) left join coord using(gene)""")
export("select * from gene_metrics order by gene", "gene.tsv")
export("select * from gene_metrics where panel104='1' or renal12='1' order by gene", "panel.tsv")
export(
    """select l.* exclude(sum_error,diff_old) from links l join coord c using(gene) where (panel104='1' or renal12='1')and l.pp80=1 order by gene,trait,h4 desc""",
    "panel_coloc.tsv",
)
export(
    """select trait,gwas_lead,ensembl,gene,model,max(h4) h4_max,min(h3) h3_min,count(*) rows_pp80,sum(strict_support) n_strict,
 count(*)over(partition by trait,gwas_lead) n_models_by_gene from links
 where pp80=1 group by 1,2,3,4,5 order by 1,2,6 desc""",
    "shared_loci.tsv.gz",
)
export(
    """select gene,ensembl,trait,model,count(*) tested,sum(pp80) pp80,sum(pp90) pp90,sum(strict_support) n_strict,
 max(h4) best_h4,first(h3 order by h4 desc,context,term) best_h3,first(context order by h4 desc,context,term) best_context,
 first(term order by h4 desc,context,term) best_term,first(gwas_lead order by h4 desc,context,term) best_gwas_lead
 from links group by 1,2,3,4 order by 1,2,3,4""",
    "trait_support.tsv.gz",
)
export(
    """select z.*,sum(cast(p_min<5e-8 as int))over(partition by project,z.chr,position) n_panel_windows_same_lead from gs z join coord c using(gene)
 where (panel104='1' or renal12='1')and source!='legacy'and p_min<5e-8 order by z.gene,p_min,project""",
    "panel_gwas.tsv",
)
# Preserve unresolved allele alignment. Exact position and unordered allele matches only.
export(
    """with g as (
 select gene,project,disease_id,trait,p_min,variant rs,chr,position,effect_allele,other_allele,effect_sign
 from gs where source!='legacy' and p_min<5e-8),
 e as (select gene,ensembl,kind,context,term,variant,adjusted,effect,
 replace(split_part(variant,':',1),'chr','')chr,try_cast(split_part(variant,':',2)as bigint) as position,
 split_part(variant,':',3)a,split_part(variant,':',4)b from qpass)
 select g.*,e.ensembl,e.kind,e.context,e.term,e.variant,e.adjusted,e.effect from g join e using(gene,chr,position)
 where(g.effect_allele=e.a and g.other_allele=e.b)or(g.effect_allele=e.b and g.other_allele=e.a)
 order by 1,2,13,14""",
    "exact_variant.tsv",
)
dump(
    """select panel104,renal12,count(*),sum(base_test>0),sum(base_q05>0),sum(interaction_q05>0),sum(coloc_test>0),sum(pp80>0),sum(pgen_q05>0),sum(ibd_cis_index>0),sum(rescan_p5e8>0)from gene_metrics group by 1,2"""
)
