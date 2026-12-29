from common import *

x = data()
markers = "CD3D MS4A1 NKG7 LST1 EPCAM COL1A1 VWF SNAP25 GFAP MBP P2RY12".split()
types = "T B NK MonoMac Epithelial Fibroblast Endothelial Neuron Astrocyte Oligodendrocyte Microglia".split()


def do(p):
    X, G = mat(p)
    out = []
    a = eligible(x[x.p == p])
    idx = pd.Index(G).get_indexer(markers)
    good = idx >= 0
    for c, y in a[a.cluster.isin(types)].groupby("cluster"):
        if len(y) < 5:
            continue
        A = X[y.id.to_numpy()][:, idx[good]].toarray()
        med = np.log2(1 + A * 1e6 / (y.depth.values[:, None] + 1)).mean(0)
        out.extend(
            [p, c, g, len(y), u, v]
            for g, u, v in zip(np.array(markers)[good], med, (A > 0).mean(0))
        )
    return out


with get_context("fork").Pool(10) as pool:
    R = pool.map(do, x.p.unique(), chunksize=1)
write(pd.DataFrame(sum(R, []), columns="p cluster gene n mean fraction".split()), "viz/markers.tsv")
v = json.loads((frozen / "categories.json").read_text())
j = arr("project") == v["project"].index("ArrayExpress/E-MTAB-14039")
y = pd.DataFrame({k: np.array(v[k])[arr(k)[j]] for k in ["donor", "modality", "lineage", "tissue"]})
z = y.groupby(["donor", "tissue", "modality", "lineage"]).size().reset_index(name="n")
z["share"] = 100 * z.n / z.groupby(["donor", "tissue", "modality"]).n.transform("sum")
wide = (
    z.pivot(index=["donor", "tissue", "lineage"], columns="modality", values="share")
    .dropna()
    .reset_index()
)
write(wide, "viz/tech.tsv")
print(wide.groupby("lineage").size().nlargest(10))
a = read("de.tsv")
ds = pd.concat([read("models/" + t + ".donors") for t in a.tag]).drop_duplicates("sid")
print(ds.shape, ds.donor.nunique(), ds.n.astype(int).sum())
write(ds.drop(columns=["cluster", "id", "dn", "dm", "lineage", "depth"]), "viz/used.tsv")
