"""Independent atlas-wide context, frozen covariates joined through V8 row indices."""

from paired import *
from perstudy.service import values, _GENES, _COVER
import json, h5py

S = W.parent / "reference_atlas/release"
P = W / "perstudy"
r = np.load(S / "analysis_rows.npy", mmap_mode="r")
assert len(r) == 23031807
c = json.loads((P / "categories.json").read_text())
u = pd.read_table(P / "units.tsv")
catalog = pd.read_table(W / "states24/public/State24_catalog.tsv").set_index("cluster")
gsets = {
    i: panels[i] for i in ["Adhesion", "Junctions", "Rolling", "Arrest", "CXCL9/10", "Endothelium"]
}
genes = sorted(set(sum(gsets.values(), [])))
ix = [_GENES.index(j) for j in genes]


def run():
    with h5py.File(S / "HiMOHub.h5ad") as f:
        don = f["obs/donor/codes"][:][r]
        bad = np.r_[-1, np.flatnonzero(f["obs/donor/categories"].asstr()[:] == "")]
        total = f["obs/total"][:][r].astype("f8")
    cat = catalog
    screen = []
    agg = []
    for i, m in u.query("keep>0").groupby("id"):
        z = np.load(P / "data" / str(i) / "cell.npz")
        p = m.project.iloc[0]
        row = z["row"]
        order = np.concatenate([np.arange(a, b) for a, b in zip(m.a, m.b)])
        assert np.array_equal(row, r[order])
        cl = np.array(c["cluster"])[z["cluster"]]
        assert pd.Index(cl).isin(cat.index).all()
        ll = z["lineage"]
        ds = don[order]
        good = ~np.isin(ds, bad)
        end = ll == c["lineage"].index("Endothelial")
        assert (end == (np.char.startswith(cl, "Endothelial."))).all()
        a = dict(
            project=p,
            id=i,
            profiles=len(row),
            linked=int(good.sum()),
            endothelial=end.sum(),
            people=len(np.unique(ds[good])),
            units=len(m),
        )
        screen.append(a)
        if (end & good).sum() < 20 * 8 or a["people"] < 8:
            continue
        key = pd.DataFrame(
            {k: z[k] for k in ["tissue", "arm", "modality", "diagnosis_code", "treatment", "site"]}
        )
        key["who"] = ds
        key["project"] = p
        code = key.groupby(key.columns.to_list(), sort=False).ngroup()
        h = key.assign(index=code).drop_duplicates("index").set_index("index")

        def cnt(mask):
            return np.bincount(code, weights=mask * 1.0, minlength=len(h)).astype("i8")

        h["Total"] = cnt(np.ones(len(ds)))
        h["Pan-immune"] = cnt(
            np.isin(
                ll,
                [
                    c["lineage"].index(j)
                    for j in [
                        "T",
                        "B",
                        "MonoMac",
                        "Plasma",
                        "NK",
                        "ILC",
                        "DC",
                        "Mast",
                        "Basophil",
                        "Neutrophil",
                        "Eosinophil",
                    ]
                ],
            )
        )
        for key1, value in [
            ("T cells", "T"),
            ("Myeloid", "MonoMac"),
            ("Plasma", "Plasma"),
            ("B cells", "B"),
        ]:
            h[key1] = cnt(ll == c["lineage"].index(value))
        for key1, pat in [("IgG", "IGHG"), ("IL1B", "IL1B"), ("Treg", "FOXP3")]:
            h[key1] = cnt(np.isin(cl, cat.index[cat.name.str.startswith(pat)]))
        h["CA4"] = cnt(cl == "Endothelial.02")
        h["All EC"] = cnt(end)
        keep = (~h.who.isin(bad)) & (h["All EC"] >= 20)
        a["EC_donors"] = h[keep].who.nunique()
        if a["EC_donors"] < 8:
            continue
        y = values(i, ix)
        for typ, mask in [("All EC", end), ("CA4", cl == "Endothelial.02")]:
            sub = h.loc[keep & (h[typ] >= 20)].copy()
            if sub.who.nunique() < 8:
                continue
            ids = np.where(mask)[0]
            raw = np.expm1(y[ids].astype("f8")) * total[order[ids], None] / 1e4
            var = pd.DataFrame(raw, columns=genes)
            var["depth"] = total[order[ids]]
            t = var.groupby(code.to_numpy()[ids]).sum(min_count=1).loc[sub.index]
            missing = var[genes].isna().groupby(code.to_numpy()[ids]).any().loc[sub.index]
            l = np.log2(1 + t[genes].mask(missing).div(t.depth, axis=0) * 1e6)
            for k, gl in gsets.items():
                sub[k] = l[gl].mean(axis=1, skipna=False)
            sub["Gap"] = sub.Junctions - sub.Adhesion
            sub["subset"] = typ
            sub["depth"] = t.depth
            for k in ["arm", "modality", "tissue", "diagnosis_code", "site", "treatment"]:
                sub[k] = sub[k].map(dict(enumerate(c[k]))).fillna("")
            agg.append(sub)
        print(i, p, a["EC_donors"], flush=True)
    t = save(screen, "atlas_scan")
    assert t.profiles.sum() == 23031807 and len(t) == 260
    f = pd.concat(agg, ignore_index=True)
    pd.to_pickle(f, Q / "atlas.pkl")
    print("eligible", f.shape)


if __name__ == "__main__":
    run()
