from atlas import *
from itertools import combinations


def agg(m, x, keys):
    g = m.groupby(keys, sort=False, observed=True)
    B = sp.csr_matrix((np.ones(len(m)), (g.ngroup(), np.arange(len(m)))))
    h = g["count"].sum().reset_index()
    return h, B @ np.nan_to_num(x), B @ (np.isfinite(x) * m["count"].values[:, None])


def atlas(m, x):
    q = ~m.tissue27.eq("No site")
    h, a, b = agg(m[q], x[q], ["tissue27", "modality", "block", "cluster"])
    rows = []
    long = []
    for (t, z), w in h.groupby(["tissue27", "modality"]):
        bc, blocks = pd.factorize(w.block)
        c = cat.index.get_indexer(w.cluster)
        u = np.zeros([len(blocks), 258, 85])
        v = np.zeros_like(u)
        u[bc, c] = a[w.index]
        v[bc, c] = b[w.index]
        sums = u.sum(1)
        yes = sums > 0
        den = yes.sum(0)
        f = (u / np.where(yes, sums, 1)[:, None, :]).sum(0) / np.maximum(1, den)
        n = (v.sum(1) * yes).sum(0)
        near = np.where(den > 0)[0]
        assert np.allclose(f.sum(0)[near], 1)
        for cl, k in cat.groupby("lineage").indices.items():
            j = f[k].sum(0)
            top = cat.name.iloc[k[f[k].argmax(0)]].to_numpy()
            rows.extend(
                [names[i], t, z, cl, j[i], den[i], int(n[i]), top[i]] for i in near if j[i] > 0
            )
        long.extend(
            [
                t,
                z,
                cat.index[k],
                cat.lineage.iloc[k],
                cat.name.iloc[k],
                int(v[:, k].max(1).sum()),
                *f[k],
            ]
            for k in np.where(v.sum((0, 2)) > 0)[0]
        )
    df = save(
        pd.DataFrame(
            rows,
            columns="program tissue modality lineage share sources profiles top_subtype".split(),
        ),
        "atlas",
    )
    save(
        pd.DataFrame(
            long,
            columns=["tissue", "modality", "cluster", "lineage", "name", "profiles_with_scores"]
            + names,
        ),
        "subtypes",
    )
    print(
        "atlas",
        df.shape,
        len(long),
        df.tissue.nunique(),
        df.program.nunique(),
        len(set(r[2] for r in long)),
        flush=True,
    )
    # Include unknown-site material in global cluster summaries. All represented profiles counted before gene coverage cut.
    info = pd.DataFrame(
        dict(
            genes=fam.genes.to_numpy(),
            program=names,
            measured=np.isfinite(x).T.astype(float) @ m["count"].values,
        )
    )
    save(info, "roster")
    q, s, n = agg(m, x, ["cluster"])
    y = cat[["lineage", "name", "profiles"]].join(
        pd.DataFrame(s / np.where(n > 0, n, np.nan), index=q.cluster, columns=names)
    )
    assert len(y) == 258
    save(y.reset_index(), "clusters")


def mapping(m, x):
    m["organ"] = m.tissue27.replace(
        dict.fromkeys(["Intestine", "Small bowel", "Ileum", "Colon", "Rectum", "Duodenum"], "Gut")
    )
    ii = (
        (m.scale == "counts")
        & (m.modality == "cell")
        & m.organ.isin(["Gut", "Skin", "Lung", "Nose", "Gingiva", "Airway", "Synovium"])
    )
    m = m[ii].reset_index(drop=True)
    x = x[ii]
    cols = ["organ", "block", "lineage"]
    h, a, b = agg(m, x, cols)
    seen = set(read(C.parent / "membership.tsv").block)
    ref = set(m.loc[m.project.str.endswith(("282122", "278330", "228421")), "block"])
    roster = m.groupby("block").project.apply(lambda y: "|".join(sorted(y.unique()))).to_dict()
    print("ref", len(ref), "seen", len(seen))
    h["projects"] = h.block.map(roster)
    h["in_NMF"] = h.block.isin(seen)
    h["in_previous"] = h.block.isin(ref)
    pd.to_pickle((h, a, b), P / "blocks.pkl")
    u = h.assign(previous=h.in_previous | h.in_NMF)
    z = u.pivot(index=["organ", "block", "previous"], columns="lineage", values="count").fillna(0)
    print(z[(z.Epithelial >= 100) & (z.MonoMac >= 100)].groupby(["organ", "previous"]).size())
    # Donor matched sensitivities.
    t = m.role.eq("donor_count")
    md, ad, bd = agg(m[t], x[t], ["organ", "block", "donor", "lineage"])
    pd.to_pickle((md, ad, bd), P / "donors.pkl")


if __name__ == "__main__":
    m, x = pd.read_pickle(P / "scores.pkl")
    atlas(m, x)
    mapping(m, x)
