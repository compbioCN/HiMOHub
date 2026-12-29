from core import *

panel = list(read("panel.tsv"))
assert len(panel) == len(gp) == 115
assert set(z["gene"] for z in panel) == gp
assert set(x["project"] for x in read("rescan_qc.tsv")) == set(
    x["project"] for x in read("rescan_targets.tsv")
)
assert len(set(r["project"] for r in read("rescan_qc.tsv"))) == 172
raw = Counter(x["gene"] for x in panel)
assert max(raw.values()) == 1 and all(z["rescan_windows"] != "0" for z in panel)
assert (
    one("select count(*),count(distinct(project,gene)),count(distinct project)from gs")[0:2][0]
    == one("select count(distinct(project,gene))from gs")[0]
)
assert (
    one(
        "select count(*)from links where summary_matches!=1 or summary_matches is null or h4<0 or h4>1 or sum_error>1e-6 or diff_old>1e-8"
    )[0]
    == 0
)
assert one("select count(*)from links where h4>=.8")[0] == 6585
assert one("select sum(strict_support)from links")[0] == 2861
assert one("select count(*)from qpass")[0] == 331139
assert one("select count(*)from protein")[0] == 8899
assert sum(1 for z in read("cis_ibd.tsv")) == 30
tab(
    "ppanel",
    "panel_gwas.tsv",
    False,
    ",types={'gene':'VARCHAR','disease_id':'VARCHAR','chr':'VARCHAR','position':'BIGINT','p_min':'DOUBLE'}",
)
export(
    """select disease_id,count(*) significant_windows,count(distinct gene) genes,count(distinct project) projects,
 count(distinct(chr,position)) lead_positions,sum(chr='6' and position between 25000000 and 34000000) chr6_extended,
 count(distinct gene)filter(not(chr='6' and position between 25000000 and 34000000)) genes_outside,count(*)filter(n_panel_windows_same_lead>1)shared
 from ppanel group by 1 order by 1""",
    "gwas_sensitivity.tsv",
)
export(
    """select trait,model,gwas_lead,ensembl,gene,count(*) n,max(h4) best_h4,sum(strict_support)strict_count from links
 where (trait,gwas_lead) in (select (trait,gwas_lead)from links join coord using(gene) where(panel104='1'or renal12='1') and pp80=1)
 and pp80=1 group by 1,2,3,4,5 order by 1,3,7 desc""",
    "alternatives.tsv",
)
s = []
for n, condition in [
    ("all", "true"),
    ("union115", "panel104='1'or renal12='1'"),
    ("candidate104", "panel104='1'"),
    ("renal12", "renal12='1'"),
]:
    s.append(
        [
            n,
            *one(
                "select count(*),sum(base_test>0),sum(base_q05>0),sum(interaction_test>0),sum(interaction_q05>0),sum(coloc_test>0),sum(pp80>0),sum(pp90>0),sum(strict_support>0),sum(protein_rows>0),sum(pgen_q05>0),sum(ibd_cis_index>0),sum(rescan_windows>0),sum(rescan_p5e8>0)from gene_metrics where "
                + condition
            ),
        ]
    )
write(
    "summary.tsv",
    "scope genes base_test base_q05 interaction_test interaction_q05 coloc_test pp80 pp90 strict_support protein_test pgen_q05 ibd_cis_index rescan_gene rescan_hit",
    s,
)
print("PASS", s)
dump(
    "select count(*),count(distinct project),count(distinct (project,chr,position)),sum(chr='6' and position between 25000000 and 34000000),count(distinct gene) filter(not(chr='6' and position between 25000000 and 34000000))from ppanel"
)
dump("select count(*),count(distinct project)from gs")
dump("select count(distinct ensembl)from links where pp80=1")
print(
    "checked prior windows", sum(int(z["previous_windows_checked"]) for z in read("rescan_qc.tsv"))
)
