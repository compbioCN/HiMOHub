from shared import *


def q(v):
    return '"' + v.replace('"', '""') + '"'


def insert(c, filename):
    name = filename.name.split(".")[0]
    title = filename.parent.name + "_" + name
    with (gzip.open if filename.suffix == ".gz" else open)(filename, "rt", newline="") as f:
        rr = csv.reader(f, delimiter="\t", quoting=csv.QUOTE_NONE)
        keys = next(rr)
        assert len(set(k.lower() for k in keys)) == len(keys), (title, keys)
        text = set(
            "idx contrast disease_id gene_id ensembl symbol gene source_id id model tissue gene_symbol block block_id source_block project unit_id unit sample_hash program feature context group design label visit donor axis site indices indices1 indices0 dropped drug variant chr trait comparison id1 id2 batch case drug cell_label lineage cell tissue_code direction_label".split()
        )
        cols = [
            q(k) + (" TEXT" if k.lower() in text or k.lower().endswith("_id") else " NUMERIC")
            for k in keys
        ]
        c.execute(f"create table {q(title)} (" + ",".join(cols) + ")")

        def rows():
            for row in rr:
                assert len(row) == len(keys), (filename, rr.line_num, len(keys), len(row))
                yield [None if i == "" else i for i in row]

        c.executemany(
            "insert into " + q(title) + " values (" + ",".join("?" * len(keys)) + ")", rows()
        )
        n = c.execute(f"select count(*) from {q(title)}").fetchone()[0]
        for k in ("gene", "disease_id", "program", "model", "idx", "feature", "project", "id"):
            if k in keys and n > 150:
                c.execute(f"create index {q(title + '_' + k + '_i')} on {q(title)}({q(k)})")
        c.execute(
            "insert into catalog values (?,?,?,?)", (title, str(filename), n, hashs(filename))
        )
        print(title, n, flush=True)


skip = set(
    "staged design adjusted units readout plan rebuilt old_markers extra_ad_members members renal_matrix renal_profiles renal_rna score_coverage response_labels patient_changes source rescan_targets mapping coordinates oral_counts donor_scores".split()
)


def add(c, name):
    for f in sorted(Path(name).glob("*.tsv*")):
        if f.name.split(".")[0] not in skip:
            insert(c, f)


if __name__ == "__main__":
    path = root / "bulk_contrasts.sqlite"
    stage = root / "atlas.tmp"
    if sys.argv[1] == "core":
        if stage.exists():
            raise SystemExit("temporary database exists")
        c = sqlite3.connect(stage)
        c.execute("pragma temp_store=MEMORY")
        c.execute("pragma cache_size=-256000")
        c.execute(
            "create table catalog (table_name text primary key, file text, rows integer, sha256 text)"
        )
        for folder in ("atlas", "genetic", "cells", "therapy", "scripts"):
            add(c, folder)
        c.execute(
            """create view comparison_effect as select c.*,e.program,e.n_gene,e.effect,e.se,e.lo,e.hi,e.p,e.q,e.drop_gene_same,e.no_flags,e.relative from atlas_contrasts c join atlas_effects e using(idx)"""
        )
        c.commit()
        c.close()
    elif sys.argv[1] == "final":
        assert stage.is_file()
        c = sqlite3.connect(stage)
        for (title,) in c.execute(
            "select table_name from catalog where table_name like ?", ("atlas_%",)
        ).fetchall():
            c.execute("drop table " + q(title))
        c.execute("delete from catalog where table_name like ?", ("atlas_%",))
        add(c, "atlas")
        add(c, "bridge")
        c.execute(
            "create view evidence_index as select g.*,i.tested_models,i.n_disease,i.n_lineages,i.site_bh,i.site_holm,i.confirmation_bh,i.confirmation_holm from genetic_gene g left join cells_candidate_index i using(gene) where g.panel104=1 or g.renal12=1"
        )
        assert c.execute("select count(*) from evidence_index").fetchone()[0] == 115
        c.execute("analyze")
        c.commit()
        assert c.execute("pragma integrity_check").fetchone()[0] == "ok"
        c.row_factory = sqlite3.Row
        save("report/catalog.tsv", [dict(r) for r in c.execute("select * from catalog order by 1")])
        c.close()
        stage.replace(path)
