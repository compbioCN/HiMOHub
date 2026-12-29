# Each route contains a fixed SELECT, the accepted exact-match filters, a sort and an interpretation note.
routes = {
    "coverage": (
        "select *,disease as disease_name from coverage",
        "disease",
        "disease_id",
        "Counts are accession-based. Several projects can reuse a cohort.",
    ),
    "project": (
        "select *,null as disease_name from projects",
        "project disease",
        "project",
        "Registration is not proof of a usable case-control contrast.",
    ),
    "priority": (
        "select * from priority",
        "gene",
        "signals desc,n_shared desc,multi_dx desc,gene",
        "Exploratory triage. Criteria are neither independent nor clinical validity measures.",
    ),
    "context": (
        "select *,disease as disease_name from gene_disease",
        "gene disease",
        "layers desc,gene,disease_id",
        "Screening by measurement type. Multiple tissues and opposing directions can coexist.",
    ),
    "program": (
        "select r.*,d.disease as disease_name from program r left join diseases d using(disease_id)",
        "lineage contrast project disease tissue program subtype level",
        "bh,p,contrast,lineage,subtype,program",
        "Exploratory gene modules. Inspect exact members and donor numbers.",
    ),
    "recurrence": (
        "select * from recurrent",
        "program lineage",
        "p,program,lineage",
        "At least two selected systems. Heterogeneity is evaluated only for identical measured members.",
    ),
    "ibd": (
        "select * from ibd_check",
        "gene subtype reference",
        "p,gene,subtype,reference",
        "E-MTAB-16999 uses the IBDverse discovery and replication strata. Donors overlap prior analyses. Effects in mean log2(1+CPM).",
    ),
    "gingiva": (
        "select * from cpg_pair",
        "gene probe",
        "p,probe",
        "GSE173081 and GSE267170 use different scales. Cell mix and technical confounding remain possible.",
    ),
    "transfer": (
        "select * from transfer",
        "gene",
        "p,gene",
        "Directional check on preselected markers. One new contrast per system with adequate group sizes.",
    ),
    "transfer_source": (
        "select a.*,d.disease as disease_name from transfer_source a left join diseases d using(disease_id)",
        "gene disease project contrast tissue",
        "gene,disease_id,project",
        "One new contrast per disease. Source blocks and sample sizes are screening rules only.",
    ),
    "coloc": (
        "select rowid as entry_id,* from coloc",
        "gene trait model",
        "h4 desc,gene,condition,trait,snp,entry_id",
        "IBDverse author-reported colocalization. Multiple tests and correlated cell states. No causal direction.",
    ),
    "gwas": (
        "select a.*,b.disease_id,b.trait,d.disease as disease_name from gwas a join traits b using(project) left join diseases d using(disease_id)",
        "gene disease project",
        "p_min,gene,project",
        "Minimum variant P in gene body plus 25 kb either side. Not gene-level significance or colocalization.",
    ),
    "pqtl": (
        "select * from pqtl",
        "gene marker",
        "p,rs,marker",
        "Selected supplemental tables, including a 50% FDR listing. Pay attention to the reported FDR, protein name and source.",
    ),
    "niche": (
        "select * from spatial_niche",
        "project target",
        "project,gsm,k,target",
        "Within-field proximity in GSE234713. Rows from one specimen are dependent.",
    ),
    "protein_flow": (
        "select * from protein_flow",
        "gene",
        "p,protein_id,cell_measure",
        "Partial correlations in paired protein and flow observations. Check influence and stratification.",
    ),
}
routes.update(
    {
        "controlled": (
            "select a.*,d.disease as disease_name from controlled a left join diseases d using(disease_id)",
            "project disease tissue",
            "q,project",
            "Difference of score changes in complete treatment vs placebo pairs. A molecular score, not a clinical endpoint.",
        ),
        "controlled_gene": (
            "select b.*,b.symbol as gene,a.disease_id,a.tissue,a.active_pairs,a.placebo_pairs,d.disease as disease_name from controlled_gene b join controlled a using(project,active) left join diseases d using(disease_id)",
            "project disease gene tissue",
            "project,p,feature",
            "Molecular difference of changes in complete pairs only. FDR within each comparison.",
        ),
        "adt": (
            "select a.*,a.job as contrast,s.source as project,s.tissue,s.disease_id,d.disease as disease_name from adt a join sc_summary s using(job) left join diseases d using(disease_id)",
            "lineage contrast disease tissue project feature",
            "p,job,lineage,feature",
            "Paired RNA and antibody tags. No signal at global FDR below 0.05.",
        ),
        "fine_composition": (
            "select a.*,a.job as contrast,s.source as project,s.tissue,s.disease_id,d.disease as disease_name from fine_composition a join sc_summary s using(job) left join diseases d using(disease_id)",
            "lineage contrast disease tissue project",
            "global_bh is null,global_bh,job,lineage",
            "Subtype fraction of all captured cells. The donor denominator may differ from expression models.",
        ),
        "sensitivity": (
            "select * from sensitivity",
            "gene subtype reference",
            "gene,subtype,cohort,reference,test",
            "IBDverse sensitivity including changes of cell proportion in percentage points.",
        ),
        "block": (
            "select * from source_block",
            "project",
            "block_id,project",
            "Conservative groups of projects possibly sharing specimens. Distinct blocks do not prove independence.",
        ),
        "trait": (
            "select a.*,d.disease as disease_name from traits a left join diseases d using(disease_id)",
            "project disease trait",
            "project",
            "Public GWAS summary statistics. A window without any valid variants cannot support a negative call.",
        ),
    }
)
routes["readout"] = (
    "select r.*,d.disease as disease_name from cell_readout r left join diseases d using(disease_id)",
    "gene disease lineage project contrast tissue",
    "gene,disease_id,id",
    "Local FDR flags for the 107 candidates. Different donor denominators are shown. Failure to detect is not equivalence. No mediation test.",
)
