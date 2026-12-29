from graph import *
from records import fixed, catalog
from shutil import copyfile
import shutil

extra = ["Stellate", "Odontoblast"]
xp = base / "rare"
xp.mkdir(exist_ok=True)


def run(a):
    t = pd.read_csv("clusters/strata.tsv.gz", sep="\t", keep_default_na=False)
    us = set(t[t.lineage == a].unit)
    mats = []
    obs = []
    g = xp / a
    g.mkdir(exist_ok=True)
    for c in catalog():
        if c["unit"] not in us:
            continue
        u = c["unit"]
        d = Path(c["path"])
        r = cache(u)
        df = pd.read_pickle(fixed / (u + ".pkl"))
        ix = np.flatnonzero(np.load("atlas/" + u + ".npz")["major"] == mi[a])
        meta = df.iloc[ix].copy()
        meta["project"] = c["project"]
        meta["block"] = c["block"]
        meta["origin"] = a
        meta["lineage"] = a
        meta["unit"] = u
        meta["pos"] = ix
        X = loadx(d)[meta.source_index.values]
        cols = np.load(r / "genes.npy")
        mats.append(limit(norm(X, int(c["scale"])), cols, len(sid)))
        obs.append(meta)
    D = pd.concat(obs, ignore_index=True)
    X = sp.vstack(mats, format="csr")
    assert X.shape[0] == len(D)
    for k in ["donor", "tissue", "mode", "label", "arm"]:
        D[k] = D[k].astype(object)
    D.to_pickle(g / "assigned.pkl")
    sp.save_npz(g / "fit.npz", X, compressed=False)
    mod, pc = pca(X, D.block.values, min(1700, int(len(D) * 0.9)), 28, panels[a])
    p, corr = correct(pc, D, D.lineage.values)
    z = unit(p)
    np.savez(g / "model.npz", **mod, Z=z)
    z.tofile(g / "Z.bin")
    cmd = ["Rscript", "scripts/graph.R", str(g), str(len(D)), str(z.shape[1]), a]
    subprocess.run(cmd, check=True)
    part = pd.read_csv(g / "partition.tsv", sep="\t")
    part.loc[part.cluster.isin(part.cluster.value_counts()[lambda x: x < 12].index), "cluster"] = 0
    part.to_csv(g / "partition.tsv", sep="\t", index=False)
    print(a, part.cluster.value_counts().to_dict(), D.donor.nunique(), time.ctime())


if __name__ == "__main__":
    with mp.get_context("fork").Pool(2) as t:
        t.map(run, extra)
