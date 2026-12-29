"""Within-person changes in the two cell-associated transcripts and held-out gut lineage maps."""

from tissue import *

rng = np.random.default_rng(87002)


def test(x, y, B=100000):
    n = len(x)
    l = standard(st.rankdata(x))
    r = standard(st.rankdata(y))
    rho = l @ r / n
    null = l[np.argsort(rng.random((B, n)), axis=1)] @ r / n
    p = (1 + sum(abs(null) >= abs(rho) - 1e-10)) / (B + 1)
    draws = rng.integers(n, size=(10000, n))
    v, w = st.rankdata(x[draws], axis=1), st.rankdata(y[draws], axis=1)
    lo, hi = np.nanquantile(
        np.mean(st.zscore(v, axis=1) * st.zscore(w, axis=1), axis=1), [0.025, 0.975]
    )
    return dict(n=n, rho=rho, p=p, lo=lo, hi=hi)


def run():
    rows = []
    res = []
    for dx, u in read("paired_part_points").groupby("dx"):
        x = u[u.g.eq("MZB1")]
        y = u[u.g.eq("DUOX2")]
        z = u[u.g.eq("PF003")]
        assert np.allclose(x.d_hist, y.d_hist) and np.allclose(z.d_hist, y.d_hist)
        s = pd.DataFrame(
            dict(
                dx=dx,
                hist=x.d_hist.values,
                MZB1=x.d_score.values,
                DUOX2=y.d_score.values,
                Ig=z.d_score.values,
            )
        )
        for k, l in [("MZB1", "DUOX2"), ("MZB1", "hist"), ("DUOX2", "hist"), ("Ig", "hist")]:
            rows.append(dict(dx=dx, a=k, b=l, **test(s[k].values, s[l].values)))
        res.append(s)
    w = pd.DataFrame(rows)
    w["q"] = st.false_discovery_control(w.p)
    save(w, "Location")
    save(pd.concat(res), "location_deltas")
    print(w.round(5).to_string(index=False))
    t = read("Parts").query("model=='Serum' and family=='Parts'")
    out = []
    for k, f in t.groupby("g"):
        a, b = [f.set_index("dx").loc[j] for j in ["CD", "UC"]]
        gap = b.beta - a.beta
        se = np.hypot(a.se, b.se)
        df = f.df.min()
        out.append(
            dict(
                group=k,
                gap=gap,
                lo=gap - st.t.ppf(0.975, df) * se,
                hi=gap + st.t.ppf(0.975, df) * se,
                p=2 * st.t.sf(abs(gap / se), df),
            )
        )
    w = pd.DataFrame(out)
    w["q"] = st.false_discovery_control(w.p)
    save(w, "Diagnosis")
    print(w)
    # Anchor source map in the two GEO projects with joint plasma and epithelial profiles.
    y = A[A.project.isin(["GEO/GSE266616", "GEO/GSE282122"])]
    y = y.copy()
    counts = y[y.lineage.isin(["Plasma", "Epithelial"])].groupby("uid").lineage.nunique()
    unit = (
        y[y.uid.isin(counts[counts == 2].index)]
        .sort_values(["profile_n", "uid"], ascending=[False, True])
        .drop_duplicates(["block", "donor"])
    )
    y = y[y.uid.isin(unit.uid)].copy()
    assert not y.duplicated(["block", "lineage", "donor"]).any()
    q = y.groupby(["project", "lineage"])[G].mean().reset_index()
    save(q, "ReplicationLineage")
    rows = []
    for src, v in y.groupby("project"):
        for k, lineage in [("DUOX2", "Epithelial"), ("MZB1", "Plasma")]:
            # paired donors; compare with their mean across other available lineages
            w = v.pivot(index="donor", columns="lineage", values=k)
            co = w.drop(columns=lineage)
            src0 = w[lineage]
            other = co.mean(axis=1)
            mask = src0.notna() & (co.notna().sum(axis=1) >= 3)
            d = (src0[mask] - other[mask]).astype(float)
            t = st.ttest_1samp(d, 0)
            rows.append(
                dict(
                    study=src,
                    gene=k,
                    lineage=lineage,
                    n=len(d),
                    mean=d.mean(),
                    lo=t.confidence_interval().low,
                    hi=t.confidence_interval().high,
                    p=t.pvalue,
                )
            )
    h = pd.DataFrame(rows)
    h["q"] = st.false_discovery_control(h.p)
    print(h.to_string(index=False))
    save(h, "LineageTests")


if __name__ == "__main__":
    run()
