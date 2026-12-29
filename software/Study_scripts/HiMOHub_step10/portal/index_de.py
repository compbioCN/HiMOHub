from base import *
from multiprocessing import get_context

xs = read(D / "de.tsv").merge(read(D / "verified_de.tsv"), on=["tag", "genes", "hits"])
z = read(D / "viz/used.tsv")
labels = z.groupby("p")[["project", "tissue", "modality"]].first().reset_index()
labels["disease"] = labels.p.map(z[z.dx != "Ref"].groupby("p").disease.first())
xs = xs.merge(labels, on="p")
xs["id"] = np.arange(len(xs))


def load(row):
    i, tag, n, nh, checksum = row
    p = D / "models" / (tag + ".de.tsv.gz")
    assert sha(p) == checksum
    y = read(p)
    assert len(y) == n and y.gene.nunique() == n and (y["adj.P.Val"] < 0.05).sum() == nh
    return [
        (g, i, a, b, c, p, q)
        for g, a, b, c, p, q in y[
            ["gene", "logFC", "CI.L", "CI.R", "P.Value", "adj.P.Val"]
        ].itertuples(index=False, name=None)
    ]


if __name__ == "__main__":
    assert len(xs) == 477
    write(xs, "models.tsv")
    c = sqlite3.connect(R / "building.sqlite")
    c.executescript(
        "pragma temp_store=memory;pragma cache_size=-600000;drop table if exists de;create table de(gene text collate nocase,id int,logFC real,lo real,hi real,pvalue real,q real);"
    )
    with get_context("fork").Pool(10) as pool:
        for j, rows in enumerate(
            pool.imap(
                load,
                xs[["id", "tag", "genes", "hits", "sha256"]].itertuples(index=False, name=None),
            )
        ):
            c.executemany("insert into de values(?,?,?,?,?,?,?)", rows)
            if j % 100 == 0:
                print(j, flush=True)
    c.execute("create index by_gene on de(gene)")
    xs.to_sql("models", c, if_exists="replace", index=False)
    c.execute("create unique index by_id on models(id)")
    print(c.execute("select count(*),count(distinct gene) from de").fetchone())
    assert c.execute("pragma integrity_check").fetchone()[0] == "ok"
    c.commit()
    c.close()
    (R / "building.sqlite").replace(R / "genome.sqlite")
