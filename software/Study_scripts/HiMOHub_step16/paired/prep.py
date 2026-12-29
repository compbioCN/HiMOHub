from raw import *
import pickle, gzip

gene = pd.read_table(R / "HiMOHub_phase2/annotation/array_map.tsv.gz", dtype=str)
gene = gene[(gene.platform == "GPL570") & (gene.status == "unique")].set_index("probe_id").symbol
print(len(gene))
data = {}
for k in ["148871", "148877"]:
    file = f.loc[f.name.eq("GSE" + k + "_series_matrix.txt.gz"), "path"].iloc[0]
    with gzip.open(file, "rt") as stream:
        for row in stream:
            if row.startswith("!series_matrix_table_begin"):
                break
        df = pd.read_table(stream, index_col=0, comment="!", low_memory=False)
    ds = a[a.project.eq("GEO/GSE" + k)].set_index("sample_id").loc[df.columns]
    print(df.shape, ds.shape, np.nanquantile(df, [0, 0.1, 0.9, 1]))
    t = df.groupby(gene).median().dropna().T
    print(t.shape)
    t = 100 * (t.rank(axis=1) - 0.5) / t.shape[1]
    t.index = pd.MultiIndex.from_frame(ds[["time_raw", "tissue", "donor_id"]])
    assert not ds.donor_id.isna().any()
    t = t.groupby(level=[0, 1, 2]).mean()
    for w in ds.time_raw.unique():
        v = t.loc[w]
        b = v.loc["whole_blood"]
        l = v.loc["sputum"]
        common = b.index.intersection(l.index)
        data[k, w] = (b.loc[common], l.loc[common])
X, P, G, U, C = pickle.load(open(R / "HiMOHub_step14/response/paired14.pkl", "rb"))
for w in [0, 1, 12]:

    def grab(loc):
        return pd.concat([G[drug, loc, w] for drug in ("adalimumab", "ustekinumab")])

    b = grab("blood")
    l = grab("skin")
    assert b.index.equals(l.index) and b.index.is_unique
    data["14509", str(w)] = b, l
for k, t in data.items():
    print(k, t[0].shape, t[1].shape)
pickle.dump(data, open(W / "inputs.pkl", "wb"))
