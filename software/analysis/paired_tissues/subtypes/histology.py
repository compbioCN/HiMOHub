from anchors import *

sys.path.insert(0, str(R / "program_families/clinical"))
import pf030 as pf


def pathology():
    w = read(P / "weights.tsv").set_index("feature").loc[features, ["rna_T", "rna_M"]].values
    with pf.closing(
        pf.sqlite3.connect(pf.source().as_uri() + "?mode=ro&immutable=1", uri=True)
    ) as db:
        ids, u = pf.cohort(db)
        mp = (
            read(R / "reference_atlas/core/ensembl.tsv")
            .drop_duplicates("gene", keep=False)
            .set_index("gene")
            .id
        )
        source = dict(db.execute("select ensg,hgnc_symbol from genes"))
        keep = {
            mp[g]: g
            for g in sorted(set(genes + ["PTPRC", "EPCAM", "CD68"]))
            if g in mp.index and source.get(mp[g]) == g
        }
        sql = (
            "select gene_id,tpm from data_rnaseq where sample_id=? and gene_id in ("
            + ",".join("?" * len(keep))
            + ")"
        )
        y = pd.DataFrame(
            [{keep[k]: np.log2(1 + v) for k, v in db.execute(sql, [i, *keep])} for i in ids]
        ).dropna(axis=1)
    t = pd.read_table(R / "program_families/clinical/data/index_site.tsv")
    z = t.merge(u[["site_idx"]].join(y), on="site_idx", validate="1:1")
    assert z.person.nunique() == len(z) == 186
    z["visit"] = 0
    z["subject"] = z.person
    z["outcome"] = z.pathology
    z["arm"] = z.dx
    z["Berlin"] = z.center.eq("Berlin").astype(int)
    print(len(keep), y.shape)
    rows = []
    points = []
    component = []
    coverage = []
    for dx, a in z.groupby("dx"):
        sc = project_scores(a, w)
        print(dx, len(a), a.bMIS.notna().sum(), a.endoscopy.notna().sum())
        for feat in features:
            coverage.append(
                dict(
                    dx=dx,
                    feature=feat,
                    measured=len(set(panels[feat]) & set(a)),
                    defined=len(panels[feat]),
                )
            )
        for end in ["pathology", "endoscopy"]:
            for adjusted in [False, True] if end == "pathology" else [False]:
                c = a[
                    ["female", "age", "ileal", "Berlin", "resected", "IPSS"]
                    + (["PTPRC", "EPCAM", "CD68"] if adjusted else [])
                ]
                X = sm.add_constant(c.join(sc[["Axis", "Ratio"]]))
                m = a[end].notna()
                X = X[m]
                X = X.loc[:, (X.std() > 1.0e-8) | (X.columns == "const")]
                assert np.linalg.matrix_rank(X) == X.shape[1] and len(X) > X.shape[1] + 2
                if end == "pathology" and adjusted:

                    def resid(z, v):
                        mat = sm.add_constant(z).values
                        return np.asarray(v) - mat @ np.linalg.pinv(mat) @ np.asarray(v)

                    x0 = X.drop(columns=["Ratio"])
                    yy = st.zscore(a.loc[m, end].values)
                    points.append(
                        pd.DataFrame(dict(dx=dx, ratio=resid(x0, X.Ratio), hist=resid(x0, yy)))
                    )
                    expr = scale(a[[k for k in genes if k in a]])
                    parts = scale(score(expr, {"Treg": mk["Treg"], "MAIT": mk["MAIT-like"]}))
                    for j in parts:
                        component.append(dict(dx=dx, feature=j, **coeff(yy, x0.join(parts), j)))
                for k in ["Axis", "Ratio"]:
                    rows.append(
                        dict(
                            dx=dx,
                            endpoint=end,
                            feature=k,
                            markers=adjusted,
                            **coeff(st.zscore(a.loc[m, end].values), X, k),
                        )
                    )
    pd.concat(points).to_pickle("histo.pkl")
    print(save(component, "hist_markers", True))
    save(coverage, "hist_coverage")
    print(save(rows, "histology", True).round(5).to_string(index=False))


if __name__ == "__main__":
    pathology()
