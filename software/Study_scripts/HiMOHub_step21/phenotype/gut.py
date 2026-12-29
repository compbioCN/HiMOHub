from bridge import *
import gzip


def baseline_projection(s, start):
    x = transform(s, raw=True)[PC]
    return (x - x[start].mean()) / x[start].std(ddof=0)


def extract():
    # GSE100833
    mf = pd.read_pickle(V / "regions/private/manifest.pkl")
    m = pd.read_pickle(V / "holdout/data/cd.pkl")[-1].copy()
    m = m[m.active.notna()].copy()
    am = pd.read_table(R / "HiMOHub_phase3_final/bulk/array_map.tsv.gz", dtype=str)
    ref = (
        am[(am.platform == m.platform.unique().item()) & am.symbol.isin(wanted)]
        .set_index("feature")
        .symbol
    )
    with gzip.open(mf[mf.name.eq("GSE100833_series_matrix.txt.gz")].path.item(), "rb") as stream:
        for l in stream:
            if l.startswith(b"!series_matrix_table_begin"):
                break
        E = pd.read_table(stream, index_col=0, comment="!")
    x = E.groupby(ref).median().T.loc[m.index]
    m = m[["who", "week", "site", "active"]].join(x)
    ky = ["who", "site", "week"]
    m = m[m.groupby(ky).active.transform("nunique").eq(1)].groupby(ky).mean().reset_index()
    v = m.drop(columns=x.columns)
    v["dx"] = "CD"
    v["study"] = "GSE100833"
    s = score(m[x.columns], m.index[m.week.eq(0)])
    v = v.join(s).join(baseline_projection(s, m.week == 0))
    # GSE282122
    d = pd.read_pickle(V / "follow/private/gut.pkl")
    y = pd.read_pickle(Q / "UMI.pkl")
    assert y.index.equals(d.index)
    w = d[["donor", "diagnosis", "site", "f"]].rename(
        columns={"donor": "who", "diagnosis": "dx", "f": "active"}
    )
    w["week"] = np.where(d.treatment == "Pre", 0, 1)
    w["study"] = "GSE282122"
    ws = score(y, d.index[d.treatment == "Pre"])
    pd.to_pickle(
        [m[["who", "week", "site", "active"] + list(x.columns)], y], Q / "gene_transfer.pkl"
    )
    w = w.join(ws).join(baseline_projection(ws, d.treatment == "Pre"))
    assert not w.duplicated(ky).any()
    print("confirmed", len(v), len(w), w[["Intensity", "Balance", fam1, fam2]].isna().sum())
    pd.to_pickle([v, w], Q / "transfer.pkl")


def allgroups():
    a = pd.read_pickle(Q / "gut_scores.pkl")
    a["active"] = a.injury
    a["study"] = "IBDome"
    a["who"] = a.pid
    a["site"] = np.where(a.ileal, "Ileum", "Colorectal")
    yield a, "IBDome", "visit_key"
    for t in pd.read_pickle(Q / "transfer.pkl"):
        for wk, d0 in t.groupby("week"):
            n = d0.study.iloc[0]
            tag = n + (" W" + str(wk) if wk > 1 else (" post" if wk == 1 else " baseline"))
            dd = d0.copy()
            dd.active *= 100
            dd["uc"] = dd.dx.eq("UC").astype(int)
            yield dd, tag, "who"


def within():
    rows = []
    for t, tag, g in allgroups():
        t = t.reset_index(drop=True)
        if g == "visit_key":
            t = t.join(pd.get_dummies(t.tissue, prefix="named", drop_first=True, dtype=float))
        else:
            t = t.join(pd.get_dummies(t.site, prefix="named", drop_first=True, dtype=float))
        base = ["uc"] if g == "who" else ["age", "female", "uc", "Berlin", "resected"]
        mm = t.groupby(g)
        w = 1 / t.groupby("who").who.transform("size")
        for spec, xs in [
            ("Markers", marker),
            ("Joint", joint),
            ("Ig", marker + [fam1]),
            ("IDO", marker + [fam2]),
        ]:
            if t[xs].isna().any().any():
                continue
            xs0 = xs + [k for k in t if k.startswith("named_")]
            h = t[xs0]
            b = mm[xs0].transform("mean")
            A = pd.concat([h - b, b.add_prefix("mean "), t[base]], axis=1)
            A.insert(0, "const", 1.0)
            k = []
            for v in A:
                z1 = A[k + [v]].values
                if np.linalg.matrix_rank(z1) > len(k):
                    k.append(v)
            A = A[k]
            assert all(z0 in A for i in xs for z0 in [i, "mean " + i])
            fit = sm.WLS(t.active.astype(float), A, weights=w).fit(
                cov_type="cluster", cov_kwds={"groups": t.who}, use_t=True
            )
            for name in xs:
                if spec in ["IDO", "Ig"] and name in marker:
                    continue
                h1, h2 = np.eye(A.shape[1])[[k.index(name), k.index("mean " + name)]]
                for contrast, vec in [("Regional", h1), ("Average", h2), ("Difference", h1 - h2)]:
                    r = fit.t_test(vec)
                    lo, hi = r.conf_int()[0]
                    rows.append(
                        [
                            tag,
                            spec,
                            name,
                            contrast,
                            len(t),
                            t.who.nunique(),
                            t[mm.who.transform("size") > 1].who.nunique(),
                            r.effect.item(),
                            lo,
                            hi,
                            r.pvalue.item(),
                        ]
                    )
    v = pd.DataFrame(
        rows,
        columns="study model variable contrast observations donors paired beta lo hi p".split(),
    )
    v["q"] = v.groupby("model").p.transform(st.false_discovery_control)
    out(v, "Regional_effects")
    print(v.query('model=="Markers" and variable=="Balance"').round(4).to_string(index=False))


def changes():
    rows = []
    for df in pd.read_pickle(Q / "transfer.pkl"):
        k = df.study.iat[0]
        base = df[df.week.eq(0)]
        for wk, t in df[~df.week.eq(0)].groupby("week"):
            ks = ["who", "site", "dx"]
            v = base.merge(t, on=ks, validate="1:1", suffixes=("", "_after"))
            v["outcome"] = v.active_after * 100
            v["uc"] = v.dx.eq("UC").astype(int)
            a = pd.get_dummies(v.site, prefix="site", drop_first=True, dtype=float)
            v = v.join(a)
            for y in joint + [fam1, fam2]:
                if v[y].isna().any():
                    continue
                v["delta"] = v[y + "_after"] - v[y]
                for scope, u in [("All", v), ("Involved", v[v.active == 1])]:
                    controls = [a0 for a0 in ["active", "uc", *a] if u[a0].nunique() > 1]
                    w = 1 / u.groupby("who").who.transform("size")
                    for pm, variable in [("Baseline", y), ("Change", "delta")]:
                        covs = controls + ([y] if pm == "Change" else [])
                        r = fit(u, "outcome", [variable], covs, cluster="who", weights=w)[0]
                        rows.append(
                            [
                                k,
                                wk,
                                scope,
                                y,
                                pm,
                                r["n"],
                                r["people"],
                                r["beta"],
                                r["lo"],
                                r["hi"],
                                r["p"],
                            ]
                        )
    u = pd.DataFrame(
        rows, columns="study week scope variable measure segments donors beta lo hi p".split()
    )
    u["q"] = u.groupby("measure").p.transform(st.false_discovery_control)
    out(u, "Segment_followup")
    print(u[u.q < 0.05].sort_values("p").head(12).round(3).to_string(index=False))


if __name__ == "__main__":
    if "--reuse" not in sys.argv:
        extract()
    within()
    changes()
