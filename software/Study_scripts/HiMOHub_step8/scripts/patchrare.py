from rare import *

cp = Path("clusters")
old = xp / "previous"
old.mkdir(exist_ok=True)


def backup(p):
    target = old / p.name
    if not target.exists():
        copyfile(p, target)
    return target


def attach():
    z = np.load(backup(cp / "expression.npz"))
    o = pd.read_csv(backup(cp / "original.tsv.gz"), sep="\t", keep_default_na=False)
    k = ~np.isin(z["lineage"], extra)
    o = o[~o.lineage.isin(extra)].copy()
    lev = pd.read_csv(backup(cp / "levels.tsv"), sep="\t")
    sy = z["symbols"]
    assert (sy == symbols).all()
    adm = {n: list(z[n][k]) for n in ["cluster", "lineage", "mean", "detected", "cells"]}
    line = [o]
    for a in extra:
        g = xp / a
        D = pd.read_pickle(g / "assigned.pkl")
        X = sp.load_npz(g / "fit.npz")
        uv = pd.read_csv(g / "umap.tsv", sep="\t").to_numpy()
        p = pd.read_csv(g / "partition.tsv", sep="\t").cluster.to_numpy()
        Z = np.load(g / "model.npz")["Z"]
        nb, dist = search(index(Z, 40), Z, 14)
        frac = (p[nb[:, 1:]] == p[:, None]).mean(1)
        ids = {}
        for v in np.unique(p):
            j = np.flatnonzero(p == v)
            cl = a + "." + str(v).zfill(2)
            if v:
                lev.loc[len(lev)] = [len(lev), cl, a]
            ids[v] = int(lev.loc[lev.cluster == cl, "index"].iloc[0])
            y = X[j].copy()
            ad = dict(
                cluster=cl,
                lineage=a,
                cells=len(j),
                mean=np.asarray(y.mean(0)).ravel(),
                detected=np.bincount(y.indices, minlength=len(sid)) / len(j),
            )
            for key, w in ad.items():
                adm[key].append(w)
        D["cluster"] = [a + "." + str(i).zfill(2) for i in p]
        line.append(
            D.groupby(["cluster", "label", "tissue", "mode", "project", "lineage"], observed=True)
            .size()
            .reset_index(name="cells")
        )
        for u, j in D.groupby("unit").indices.items():
            path = Path("atlas", u + ".npz")
            R = dict(np.load(backup(path)))
            r = D.pos.values[j]
            R["cluster"][r] = np.array([ids[i] for i in p[j]])
            R["within"][r] = uv[j]
            R["vote"][r] = frac[j].astype("f")
            np.savez(path, **R)
        print(a, len(D), len(ids), len(set(D.unit)))
    lev.to_csv(cp / "levels.tsv", sep="\t", index=False)
    tab = pd.concat(line, ignore_index=True)
    assert tab.cells.sum() == sum(adm["cells"]) == 27327813
    tab.to_csv(
        cp / "original.tsv.gz",
        sep="\t",
        compression={"method": "gzip", "compresslevel": 1},
        index=False,
    )
    np.savez(cp / "expression.npz", symbols=sy, **{k: np.asarray(v) for k, v in adm.items()})


if __name__ == "__main__":
    attach()
