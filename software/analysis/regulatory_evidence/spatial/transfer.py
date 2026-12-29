"""Apply the same targeted, separately ranked gene halves to matched reference atlas pseudobulks."""

from grid import *

sys.path.insert(0, str(R / "program_catalog/coordination"))
import compare as co

assert np.array_equal(
    np.load(co.prev / "population/archive_row.npy", mmap_mode="r"),
    np.load(R / "reference_atlas/release/analysis_rows.npy", mmap_mode="r"),
)
sites = pd.read_table(D / "ColonGenes.tsv")
programs = ["IFN", "Early", "S100", "Stress", "Complement"]
gs = [list(sites.loc[sites.program == k, "gene"]) for k in programs]
S, C = co.tables(gs, None)
u = co.x.query("modality=='cell' and lineage in ['MonoMac','T']")
est = []
for (proj, tis), v in u.groupby(["project", "tissue"]):
    w = v[v.lineage == "MonoMac"].merge(v[v.lineage == "T"], on="uid")
    if len(w) < 20:
        continue
    a, b = (v[v.lineage == l].set_index("uid", drop=False).loc[w.uid] for l in ["MonoMac", "T"])
    assert not a.donor.duplicated().any()
    K = co.model([a, b])
    df = len(w) - np.linalg.matrix_rank(K) - 1
    if df < 10:
        continue
    ia, ib = co.ids(a), co.ids(b)
    assert (co.x.uid.values[ia] == co.x.uid.values[ib]).all()
    sel = (
        (
            np.isfinite(S[ia]).all(0)
            & np.isfinite(S[ib]).all(0)
            & (C[ia].mean(0) >= 0.2)
            & (C[ib].mean(0) >= 0.2)
        )
        .reshape(-1, 2)
        .all(1)
    )
    if not sel.any():
        continue
    e = np.repeat(sel, 2)
    U, V = np.split(co.rankcov(K, np.c_[S[ia][:, e], S[ib][:, e]]), 2, axis=1)
    for g, (r1, r2) in zip(np.array(programs)[sel], co.cross(U, V, df)):
        est.append(
            dict(
                project=proj,
                tissue=tis,
                source=a.block.iloc[0],
                n=len(a),
                df=df,
                program=g,
                oe=r1,
                eo=r2,
                r=(r1 + r2) / 2,
            )
        )
e = (
    pd.DataFrame(est)
    .sort_values(["n", "df", "project", "tissue"], ascending=[False, False, True, True])
    .drop_duplicates(["program", "source"])
)
table(e.drop(columns="source"), "AtlasBySource")
rows = []
for g, v in e.groupby("program"):
    r, lo, hi, p, tau = co.meta(v.r.values, v.df.values)
    rows.append(
        dict(
            program=g,
            sources=len(v),
            n=v.n.sum(),
            sites=v.tissue.nunique(),
            mean=r,
            lo=lo,
            hi=hi,
            p=p,
            tau=tau,
        )
    )
a = pd.DataFrame(rows)
a["q"] = st.false_discovery_control(a.p)
table(a, "AtlasTests")
print(a.round(6).to_string(index=False))
print(e.query("program=='Early'")[["tissue", "n", "r"]].to_string(index=False))
s = pd.read_table(D / "cosmx_pairs.tsv")
d = s[s["mode"].eq("Local")].pivot(index=["specimen", "pair"], columns="program", values="r")
t = pd.DataFrame([dict(pair=k, **summary(v.Early - v.IFN)) for k, v in d.groupby("pair")])
t["q"] = st.false_discovery_control(t.p)
table(t, "ColonContrast")
print(t.query('pair=="MNP–T"'))
