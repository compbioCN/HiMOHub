from combine import *


def extend():
    file = Path(os.environ["SC_CACHE"]) / "combined.sqlite"
    add.connect(file)
    c = add.con
    with c:
        assert not sql("select name from sqlite_master where name='extra_added'").fetchone()
        if Path("extra/analysis/summary.tsv").exists():
            add.single("extra")
        sql("delete from program")
        table("program", "analysis/programs.tsv", append=True)
        sql("delete from recurrent")
        table("recurrent", "analysis/recurrent_programs.tsv", append=True)
        sql("create table extra_added as select count(*) as total from sc_summary")
    stats(c, True)
    c.close()


if __name__ == "__main__":
    extend()
