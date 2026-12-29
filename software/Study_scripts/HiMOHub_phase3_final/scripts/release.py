import add, overview, priority, paired_readout
from add import sql, table
from base import *
import shutil


def run():
    tmp = Path(os.environ["SC_CACHE"])
    out = ROOT / ".release.sqlite"
    shutil.copyfile(tmp / "combined.sqlite", out)
    add.connect(out)
    c = add.con
    c.row_factory = sqlite3.Row
    with c:
        table(
            "controlled",
            "bulk/controlled_changes.tsv",
            "active_change placebo_change difference lo hi p q",
            "active_pairs placebo_pairs n_panel n_test n_fdr",
        )
        table("controlled_gene", "bulk/controlled_genes.tsv.gz", "effect se lo hi p fdr")
        table("source_block", "bulk/reuse_blocks.tsv", "", "n_modeled")
        table(
            "adt",
            "extra/adt/effects.tsv",
            "effect se lo hi p fdr global_fdr",
            "n1 n0 cells1 cells0",
        )
        table(
            "traits",
            "genetics/trait.tsv",
            "",
            "rows coordinates invalid_p_window windows positive_windows",
        )
        table("gwas", "genetics/gwas.tsv.gz", "p_min", "position n_variant_rows rows_below_5e8")
        assert sql("select count(*)from traits where scan='ok'").fetchone()[0] == 956
        sql("""ALTER TABLE traits ADD COLUMN usable INTEGER""")
        sql("UPDATE traits SET usable=(windows>0)")
        sql("create index gw_gene on gwas(gene COLLATE NOCASE)")
        sql("create index gw_trait on traits(project)")
        sql("create index gw_project on gwas(project)")
        overview.coverage(c)
        table("h5ad", "inventory/h5ad.tsv")
        table("projects", "inventory/project.tsv", "", "keys")
        table(
            "coverage",
            "inventory/disease.tsv",
            "",
            "registered projects comparisons sc_sources bulk_sources methyl_sources gwas_sources",
        )
        sql(
            "UPDATE projects SET reason='No comparable harmonized coordinates. Do not interpret as negative.' where project in (select 'GWAS Catalog/'||project from traits where usable=0)"
        )
        priority.build(c)
        table(
            "priority",
            "analysis/priority.tsv",
            "transfer_bh max_h4",
            "n_project n_disease multi_dx n_shared positive opposite ibd_pairs gwas_tested gwas_hit non_rna signals",
        )
        table(
            "gene_disease",
            "analysis/gene_disease.tsv",
            "coloc_max",
            "layers bulk_tested bulk_hit cell_tested cell_hit spatial_tested spatial_hit protein_tested protein_hit cpg_tested cpg_hit windows",
        )
        sql("CREATE INDEX gd_gene on gene_disease(gene COLLATE NOCASE)")
        sql("CREATE INDEX tt_coloc on coloc(candidate,gene,trait)")
        sql("CREATE INDEX projects_id on projects(project)")
        paired_readout.add(c)
        sql(
            "update comparison set notes=notes||' / same source as the other emphysema release. Overlapping cells, not independent replication' where contrast in ('Emp_immune','Emp_nonimmune','Emphysema_lung')"
        )
        sql("ANALYZE")
        assert not c.execute("pragma foreign_key_check").fetchall()
        assert sql("PRAGMA quick_check").fetchone()[0] == "ok"
        stat = {
            t: sql("select count(*) from " + t).fetchone()[0]
            for t in [
                "traits",
                "gwas",
                "projects",
                "priority",
                "gene_disease",
                "coverage",
                "coloc",
                "pqtl",
                "program",
                "recurrent",
                "fine_composition",
                "cell_readout",
                "measurement",
                "comparison",
            ]
        }
        assert stat["traits"] == 956 and stat["projects"] == 3142 and stat["priority"] == 107
        stat.update(
            gwas_scanned=sql("select count(*) from traits where scan='ok'").fetchone()[0],
            mapped_coloc=sql("select count(*) from coloc where gene is not null").fetchone()[0],
            h4_supported=sql("select count(*) from coloc where h4>=.8").fetchone()[0],
        )
        Path("logs/tables.json").write_text(json.dumps(stat, indent=2))
        print(stat, flush=True)
    c.close()
    dest = ROOT / "HiMOHub_atlas.sqlite"
    out.replace(dest)


if __name__ == "__main__":
    run()
