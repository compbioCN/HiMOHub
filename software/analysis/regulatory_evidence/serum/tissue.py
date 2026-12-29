from parts import *

E = R / "multiomics/ecology"
assert np.array_equal(
    np.load(R / "program_discovery/discovery/population/archive_row.npy", mmap_mode="r"),
    np.load(R / "reference_atlas/release/analysis_rows.npy", mmap_mode="r"),
)
Y = np.load(E / "logcpm.npz")
R1 = read("source_rows", E)
Z = pd.DataFrame(Y["Z"], columns=Y["genes"])
assert len(R1) == len(Z)
R1 = R1[(R1.modality == "cell") & R1.tissue.str.contains("ileum|intestin|colon|rectum")]
A = R1.join(Z[G])


def analyze():
    by = ["block", "lineage"]
    y = A.sort_values(["n", "uid"], ascending=[False, True]).drop_duplicates(by + ["donor"])
    used = y.groupby(by).n.transform("size") >= 5
    agg = y.loc[used].groupby(by)[G].mean()
    out = agg.groupby("lineage").mean()
    save(out.reset_index(), "CellLevels")
    save(
        agg.reset_index()
        .groupby("lineage")
        .agg(sources=("block", "size"))
        .join(y[used].groupby("lineage").agg(records=("n", "size"), cells=("n", "sum")))
        .reset_index(),
        "CellScope",
    )
    print(out[["MZB1", "DUOX2", "IGHG2", "DUOXA2", "JCHAIN"]].round(2))
    site = A[A.lineage.isin(["Plasma", "Epithelial"])]
    s = site[site.lineage.eq("Plasma")].merge(
        site[site.lineage.eq("Epithelial")],
        on=["uid", "block", "donor", "tissue", "disease", "tissue_state", "project"],
        suffixes=("_P", "_E"),
    )
    s["min_count"] = s[["n_P", "n_E"]].min(axis=1)
    s = s.sort_values(["min_count", "uid"], ascending=[False, True]).drop_duplicates(
        ["block", "donor"]
    )
    print(s.groupby(["block", "disease", "tissue_state"]).size())
    print("totals", len(s), s["MZB1_P"].isna().sum(), s.DUOX2_E.isna().sum())
    v = s[(s.tissue_state.isin(["inflamed", "uninflamed"])) & (s.disease == "Crohn disease")]
    print(v.groupby(["project", "tissue_state"]).size())
    t = []
    for k in ["n_P", "n_E", "MZB1_P", "DUOX2_E", "IGHG2_P", "IGHA1_P", "JCHAIN_P"]:
        m = v[k] / v.profile_n_P if k.startswith("n_") else v[k]
        g = v.tissue_state == "inflamed"
        y = m[g].dropna()
        z = m[~g].dropna()
        test = st.ttest_ind(y, z, equal_var=False)
        t.append(dict(k=k, n1=len(y), n0=len(z), y=y.mean(), z=z.mean(), p=test.pvalue))
    a = pd.DataFrame(t)
    a["q"] = st.false_discovery_control(a.p)
    save(a, "CellDifference")
    print(a.round(4).to_string(index=False))
    save(
        v[
            [
                "project",
                "tissue_state",
                "n_P",
                "n_E",
                "MZB1_P",
                "DUOX2_E",
                "IGHG2_P",
                "IGHA1_P",
                "JCHAIN_P",
                "profile_n_P",
            ]
        ],
        "cell_points",
    )


def condition():
    q = add(load())
    a = q[q.index_visit].merge(index[["site_idx"] + protein], on="site_idx", validate="1:1")
    a["Berlin"] = a.center.eq("Berlin").astype(int)
    rows = []
    points = []
    for dx, u in a.groupby("dx"):
        U, var, *_ = pcs(u)
        kept = np.searchsorted(np.cumsum(var), 0.7) + 1
        K = np.c_[u[ip].values, U[:, :kept]]
        y = standard(u.pathology.values)
        for mode, ctl in [("Serum", K), ("SerumCell", np.c_[K, u[extra]])]:
            for k, other in [("MZB1", "DUOX2"), ("DUOX2", "MZB1")]:
                x = standard(u[k].values)
                rows.append(dict(dx=dx, model=mode, gene=k, **fit(x, y, np.c_[ctl, u[other]])))
            for k1, k2 in [("MZB1", "DUOX2")]:
                rows.append(
                    dict(
                        dx=dx,
                        model=mode,
                        gene="Association",
                        **fit(standard(u[k1].values), standard(u[k2].values), ctl),
                    )
                )
            if mode == "Serum":
                C = np.c_[np.ones(len(u)), ctl]
                p = standard(u[["pathology", "MZB1", "DUOX2", "PF003"]].values)
                rv = p - C @ (np.linalg.pinv(C) @ p)
                points.append(
                    pd.DataFrame(rv, columns=["pathology", "MZB1", "DUOX2", "PF003"]).assign(dx=dx)
                )
    w = pd.DataFrame(rows)
    w["q"] = st.false_discovery_control(w.p)
    save(w, "Adjusted")
    print(w[["dx", "model", "gene", "beta", "q"]].round(4))
    save(pd.concat(points), "after_serum")
    m = read("paired_part_points")
    for diagnosis, v in m.groupby("dx"):
        q = v[v.g == "MZB1"]
        r = v[v.g == "DUOX2"]
        assert np.allclose(q.d_hist, r.d_hist)
        print(diagnosis, st.spearmanr(q.d_score, r.d_score))


if __name__ == "__main__":
    analyze()
    condition()
