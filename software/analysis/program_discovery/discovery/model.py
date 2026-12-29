from common import *

folder = d / "models"
folder.mkdir(exist_ok=True)


def create(p):
    a = z[z.p == p]
    X, G = mat(p)
    meta = []
    for c, u in a.groupby("cluster"):
        for dx in gg(u):
            spec = prep(u, dx)
            if spec is None:
                continue
            b, D, batch = spec
            tag = p + "__" + dx + "__" + c
            fn = folder / tag
            m = X[b.id.to_numpy()].toarray()
            pd.DataFrame({"gene": G}).to_csv(str(fn) + ".gene", sep="\t", index=False)
            m.astype("<i4").tofile(str(fn) + ".bin")
            write(D, str(fn) + ".design")
            write(b, str(fn) + ".donors")
            meta.append(
                [
                    tag,
                    p,
                    dx,
                    c,
                    u.block.iloc[0],
                    len(b),
                    int(D.case.sum()),
                    len(b) - int(D.case.sum()),
                    b.dn.sum(),
                    len(D.columns),
                    batch,
                    ",".join(D.columns),
                ]
            )
    return meta


if __name__ == "__main__":
    z = eligible(data())
    with get_context("fork").Pool(10) as pool:
        result = sum(pool.map(create, sorted(z.p.unique())), [])
    write(
        pd.DataFrame(
            result,
            columns="tag p dx cluster block n case ref profiles dfX batch covariates".split(),
        ),
        "designs.tsv",
    )
    print(len(result))
