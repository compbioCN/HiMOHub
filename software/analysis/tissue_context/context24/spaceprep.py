from models import *

d = pd.read_pickle(W / "regions/private/manifest.pkl")
V = W / "spatial23/private"
K = R / "program_discovery/spatial_reg/data"
features = ["fov", "cell_ID", "C1QA", "CCL20", "CCR6", "CXCL10", "IFNG", "IL17A", "STAT1", "CXCL9"]
feat = pd.read_table(K / "renal_features.tsv")
x = sp.load_npz(K / "renal_matrix.npz")
gs = [g for g in features if g in set(feat.gene)]
h = pd.DataFrame(x[:, [feat.gene.tolist().index(g) for g in gs]].toarray(), columns=gs)
ref = pd.read_pickle(V / "xen.pkl")
assert np.array_equal(h.CXCL9, ref.CXCL9)
h.to_pickle(Q / "kid.pkl")
for r in d[d.projects.eq("GEO/GSE234713") & d.name.str.contains("exprMat_file")].itertuples():
    lab = r.name.split("_exprMat")[0].split("_", 1)[1]
    a = pd.read_pickle(V / ("cos_" + lab + ".pkl"))
    y = pd.read_csv(r.path, usecols=lambda c: c in features, dtype="int32")
    t = a[["fov", "cell_ID"]].merge(y[y.cell_ID > 0], validate="1:1", on=["fov", "cell_ID"])
    assert len(t) == len(a)
    for key in set(t) & set(a):
        assert np.array_equal(t[key], a[key])
    print(lab, len(t), flush=True)
    t.to_pickle(Q / ("cos_" + lab + ".pkl"))
