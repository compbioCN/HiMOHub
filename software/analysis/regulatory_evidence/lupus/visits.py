from probe import root, reference_atlas, raw, np, pd, Path
import json, sys
from scipy import sparse as sp, stats as st

H = Path(__file__).resolve().parent
S15 = root / "differential_expression"
S14 = root / "multiomics/perstudy"
G = root / "program_discovery/discovery"
C = S15 / "cellstate"
sys.path.insert(0, str(C / "bridge"))
from rebuild import activity, M


def read(p):
    return pd.read_table(p, keep_default_na=False, low_memory=False)


def extract():
    from time import time

    start = time()
    data = raw()
    at = read(S14 / "units.tsv")
    at = at[at.id == 17]
    frame = read(reference_atlas / "core/final.tsv").set_index("unit")
    selected = np.load(reference_atlas / "release" / "analysis_rows.npy", mmap_mode="r")
    assert selected.size == 23031807
    cells = np.load(S14 / "data/17/cell.npz")
    cat = json.load(open(S14 / "categories.json"))
    ids = read(G / "models/218acb_blood__01.02__T.donors")
    genes = read(G / "models/218acb_blood__01.02__T.gene").gene.values
    allgenes = read(reference_atlas / "core/genes.tsv").gene.values
    gindex = pd.Index(allgenes).get_indexer(genes)
    assert np.array_equal(allgenes[gindex], genes)
    dfs = []
    for u in at.itertuples():
        assert u.scale == "counts"
        idx = selected[u.a : u.b]
        assert np.array_equal(cells["row"][u.local : u.local + u.keep], idx)
        f = idx - u.start
        meta = pd.read_pickle(reference_atlas / "core/metadata" / (u.unit + ".pkl")).iloc[f]
        rawindex = np.load(reference_atlas / "core/units" / u.unit / "final.npy")[f]
        assert np.array_equal(rawindex, meta.source_index)
        k = data.iloc[meta.row].copy()
        k["donor"] = meta.donor.values
        k["cell"] = np.asarray(cat["cluster"])[cells["cluster"][u.local : u.local + u.keep]]
        k["row"] = rawindex
        k["unit"] = u.Index
        dfs.append(k)
    d = pd.concat(dfs, ignore_index=True)
    assert (
        len(d) == at.keep.sum()
        and d.donor.nunique() == 261
        and (d.groupby("donor", observed=True).donor_id.nunique() == 1).all()
    )
    assert (
        d.sample_uuid.nunique() == 274
        and (d.groupby(["donor", "disease_state"], observed=True).sample_uuid.nunique() == 1).all()
    )
    d["sid"] = d.groupby(["donor", "disease_state"], observed=True).ngroup()
    d["T"] = d.cell.str.startswith("T.")
    for j, i in [("T.09", "reg"), ("T.13", "mait")]:
        d[i] = d.cell.eq(j)
    d["rest"] = d["T"] & ~d.reg & ~d.mait
    d["areg"] = d.ct_cov.eq("T4_reg")
    d["amait"] = d.ct_cov.eq("T_mait")
    d["all_T"] = d.ct_cov.str.startswith(("T", "CytoT"))
    f = d.groupby("sid")[["T", "reg", "mait", "rest", "areg", "amait", "all_T"]].sum()
    f = f.join(
        d.groupby("sid")[
            ["donor", "disease_state", "Processing_Cohort", "self_reported_ethnicity", "sex"]
        ].first()
    ).rename(columns={"disease_state": "state", "self_reported_ethnicity": "ethnicity"})
    f = f.merge(
        ids[["donor", "age_num", "dn", "dx"]], on="donor", validate="many_to_one", how="left"
    )
    assert not f.dn.isna().any() and (f.dx.eq("Ref") == f.state.eq("na")).all()
    print(
        "n",
        len(d),
        "T",
        d["T"].sum(),
        ids.dn.sum(),
        f["T"].sum(),
        ids.n.sum(),
        d.cell.value_counts().head(),
        (
            f.groupby("donor", observed=True)["T"].sum().reindex(ids.donor).to_numpy()
            - ids.dn.to_numpy()
        ).min(),
        (
            f.groupby("donor", observed=True)["T"].sum().reindex(ids.donor).to_numpy()
            - ids.dn.to_numpy()
        ).max(),
    )
    chk = f["T"] == f["dn"]
    print(pd.crosstab(f.state, chk), chk.sum(), f.loc[chk, "donor"].nunique())
    assert f.loc[chk, "donor"].nunique() == 261
    print("Selected profiles", len(d), "T cells", int(f["T"].sum()), "visits", len(f))
    print(f.groupby("state", observed=True)[["T", "rest", "reg", "mait"]].min())
    cols = ["T", "rest"]
    y = np.zeros((len(cols), len(f), len(genes)), dtype=np.int32)
    for u, h in d.groupby("unit"):
        z = at.loc[u]
        colsidx = np.load(reference_atlas / "core/units" / z.unit / "genes.npy")
        colmask = colsidx >= 0
        assert np.array_equal(np.sort(np.unique(colsidx[colmask])), np.sort(gindex))
        ix = pd.Index(gindex).get_indexer(colsidx[colmask])
        v = sp.load_npz(reference_atlas / z.matrix).tocsr()
        keep = h["T"].values
        xx = v[h.row.to_numpy()[keep], :]
        del v
        for j, col in enumerate(cols):
            mask = h[col].to_numpy()[keep]
            count = sp.csr_matrix(
                (
                    np.ones(mask.sum(), dtype=np.int32),
                    (h.sid.to_numpy()[keep][mask], np.flatnonzero(mask)),
                ),
                shape=(len(f), int(keep.sum())),
            )
            per = (count @ xx).tocoo()
            sel = colsidx[per.col] >= 0
            remap = np.full(len(colmask), -1)
            remap[colmask] = ix
            np.add.at(y[j], (per.row[sel], remap[per.col[sel]]), per.data[sel].astype(np.int32))
        del xx
        print("Unit", u, "elapsed", round(time() - start), flush=True)
    old = np.fromfile(G / "models/218acb_blood__01.02__T.bin", dtype="<i4").reshape(-1, len(genes))
    for j in range(2):
        new = np.zeros_like(old)
        np.add.at(new, pd.Index(ids.donor).get_indexer(f.loc[chk, "donor"]), y[j, chk])
        if j == 0:
            assert np.array_equal(old, new)
        else:
            np.savez_compressed(H / "tmp_pseudobulk.npz", y=y[j], gene=genes.astype("U"))
    f["balance"] = np.log2((f.reg + 0.5) / (f.mait + 0.5))
    f["regfreq"] = np.log2((f.reg + 0.5) / (f["T"] + 1))
    f["maitfreq"] = np.log2((f.mait + 0.5) / (f["T"] + 1))
    f["source_balance"] = np.log2((f.areg + 0.5) / (f.amait + 0.5))
    f["STAT1"] = activity(genes, y[1], f.state.ne("na").values.astype(int))
    # No personal identifiers in the working cache. Keep only a random cohort-specific pairing index.
    m = np.random.default_rng(7250).permutation(f.donor.nunique())
    f["pair"] = m[pd.factorize(f.donor, sort=False)[0]]
    f.drop(columns=["donor", "dn", "dx"]).to_pickle(H / "tmp_data.pkl")
    return f


if __name__ == "__main__":
    extract()
