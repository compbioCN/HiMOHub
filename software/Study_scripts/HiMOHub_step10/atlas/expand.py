from lib import *
import factors
from multiprocessing import get_context

path = P / "factors"
path.mkdir(exist_ok=True)


def getmat(p):
    if p.startswith("ex"):
        return read_csr(P / "foundation" / (p + ".npz")), genes[
            np.load(P / "foundation" / (p + ".genes.npy"))
        ]
    return mat(p)


def file(p, c):
    nm = p + "__" + c + ".npz"
    a = prev / "nmf" / nm
    return a if a.exists() else path / nm


def allx():
    x = selected()
    xx = df("foundation/extra.tsv.gz")
    xx["dx"] = np.where(xx.reference_class == "control", "Ref", xx.diagnosis_code)
    xx["sid"] = xx.uid + 100000
    xx["lineage"] = xx.cluster.str.split(".").str[0]
    return pd.concat([x, xx], ignore_index=True)


if __name__ == "__main__":
    factors.out = path
    factors.mat = getmat
    X = allx()
    x = eligible(X)
    tasks = []
    for (p, c), a in x.groupby(["p", "cluster"]):
        if len(a) < 15 or c == "Total":
            continue
        assert a.donor.nunique() == len(a)
        tasks.append((len(tasks) + 5000, p, c, a.id.to_numpy()))
    print("combos", len(tasks))
    with get_context("fork").Pool(22) as pool:
        for i, w in enumerate(
            pool.imap_unordered(factors.do, [q for q in tasks if not file(q[1], q[2]).exists()])
        ):
            if i % 50 == 0:
                print(i)
    meta = x.groupby("p").first()
    records = []
    curves = []
    for i, p, c, ids in tasks:
        z = np.load(file(p, c))
        assert np.array_equal(z["idx"], ids)
        for j, h in enumerate(z["H"]):
            o = np.argsort(-h)[:30]
            r = meta.loc[p]
            md = x[(x.p == p) & (x.cluster == c)]
            dx = "|".join(
                sorted(set(dx for dx in md.dx if dx not in ["Ref", ""] and "|" not in dx))
            )
            records.append(
                [
                    p,
                    c,
                    c.split(".")[0],
                    j + 1,
                    len(ids),
                    int(z["k"]),
                    z["sim"][:, j].mean(),
                    z["G"][o[0]],
                    "|".join(z["G"][o]),
                    "|".join(map(str, h[o])),
                    r.project,
                    r.block,
                    r.tissue,
                    r.modality,
                    dx,
                ]
            )
        for row in z["grid"]:
            curves.append([p, c, len(ids), int(z["k"]), *row])
    f = pd.DataFrame(
        records,
        columns="p cluster lineage j n k stability top members weights project block tissue modality dx".split(),
    )
    f["id"] = f.p + "__" + f.cluster + "__" + f.j.astype(str)
    write(f, "catalog.tsv")
    write(
        pd.DataFrame(curves, columns="p cluster n k rank loss stability worst train".split()),
        "grid.tsv",
    )
    n = pd.DataFrame({"cluster": list(key.cluster.unique()) + sorted(key.lineage.unique())})
    n["level"] = np.where(n.cluster.str.contains(r"\."), "subtype", "lineage")
    for k, m in [
        ("donors", x.groupby("cluster").donor.nunique()),
        ("max_n", x.groupby(["cluster", "p"]).size().groupby("cluster").max()),
        ("fits", f.groupby("cluster").p.nunique()),
        ("sources", f.groupby("cluster").block.nunique()),
        ("factors", f.groupby("cluster").size()),
    ]:
        n[k] = n.cluster.map(m).fillna(0).astype(int)
    n["status"] = np.select(
        [n.fits > 0, n.donors == 0],
        ["modeled", "no eligible donor aggregates"],
        default="fewer than 15 in any stratum",
    )
    write(n, "eligibility.tsv")
    print(n.groupby("level").agg(dict(cluster="size", fits="sum", factors="sum")))
    print(n[n.fits > 0].groupby("level").size())
