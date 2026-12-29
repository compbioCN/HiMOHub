"""Read each public project, check original donor and fitted model membership and all 12M values."""

from design import *
import service, hashlib, io, multiprocessing as mp


def one(v):
    i, k, case, ref, paired, cl, step = v
    args = {"id": i, "model": k, "view": "genes"}
    p = service.query(dict(id=i))
    c, m, path = service.getmodel(args, p)
    fm = path.parent / (k + ".donors") if step else D / "matrices" / c["key"] / (cl + ".donors")
    donors = read(fm)
    x = donors.dx.ne("Ref") if step else donors.group.eq("1")
    d1 = set(donors[x].donor)
    d0 = set(donors[~x].donor)
    assert len(d1) == case and len(d0) == ref and len(donors) == case + ref
    assert (d1 == d0 if paired else d1.isdisjoint(d0)) and "" not in d1 | d0
    name, buf = service.download(args)
    tab = pd.read_table(
        io.BytesIO(buf), compression="gzip", keep_default_na=False, dtype={"gene": str}
    )
    assert len(tab) == m["genes"] and tab["adj.P.Val"].lt(0.05).sum() == m["hits"]
    assert tab.gene.is_unique and np.isfinite(tab.iloc[:, 1:].values).all()
    assert np.allclose(
        stats.false_discovery_control(tab["P.Value"].to_numpy()),
        tab["adj.P.Val"].to_numpy(),
        rtol=1e-6,
        atol=1e-12,
    )
    assert (tab["CI.L"] <= tab.logFC).all() and (tab["CI.R"] >= tab.logFC).all()
    return dict(id=i, key=k, genes=len(tab), sha256=hashlib.sha256(buf).hexdigest())


if __name__ == "__main__":
    f = service.query(dict(view="status"))
    assert f["completed"]
    work = []
    for i in range(260):
        p = service.query(dict(id=i))
        assert service.query(dict(project=p["project"])) == p
        if not p["contrasts"]:
            assert p["reason"]
        for c in p["contrasts"]:
            n = c["prop_n"]
            a = dict(id=i, contrast=c["key"], view="proportions")
            assert service.query(a)["total"] == n
            if n:
                assert len(service.download(a)[1].decode().splitlines()) == n + 1
            for mm in c["models"]:
                work.append(
                    (
                        i,
                        mm["key"],
                        mm["n_case"],
                        mm["n_ref"],
                        c["paired"],
                        mm["cluster"],
                        c["tier"] == "Primary",
                    )
                )
            if c["models"]:
                arg = dict(id=i, model=c["models"][0]["key"], view="genes", limit=2)
                res = service.query(arg)
                json.dumps(res, allow_nan=False)
                assert len(res["rows"]) == 2
                topgene = res["rows"][1]["gene"]
                assert service.query(dict(**arg, q=topgene))["rows"][0]["gene"] == topgene
    print("Checking", len(work), "models", flush=True)
    with mp.get_context("fork").Pool(4) as pool:
        a = pd.DataFrame(pool.map(one, work))
    assert f["gene_tests"] == a.genes.sum()
    assert (
        a.merge(read(G / "verified_de.tsv"), left_on="key", right_on="tag").eval(
            "sha256_x==sha256_y"
        )
    ).all()
    write(a, D / "verified.tsv")
    print("Verified", len(a), a.genes.sum(), flush=True)
