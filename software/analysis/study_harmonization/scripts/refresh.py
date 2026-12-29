from base import *
import add, overview

with sqlite3.connect("HiMOHub_atlas.sqlite") as c:
    c.row_factory = sqlite3.Row
    overview.coverage(c)
    add.con = c
    c.execute("drop table if exists h5ad")
    add.table("h5ad", "inventory/h5ad.tsv")
    c.execute("delete from projects")
    add.table("projects", "inventory/project.tsv", append=True)
    assert (
        c.execute("select count(*) from projects where reason like 'No comparable%'").fetchone()[0]
        == 9
    )
    assert (
        c.execute(
            "select count(*) from h5ad where stage3_disposition like 'H5AD present%'"
        ).fetchone()[0]
        == 0
    )
    assert c.execute("select count(*) from projects").fetchone()[0] == 3142
