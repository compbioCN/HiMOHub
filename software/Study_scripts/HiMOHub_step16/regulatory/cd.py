from base import *
import statsmodels.api as sm
from itertools import combinations


def adj(d, field="p"):
    d = pd.DataFrame(d).copy()
    d["q"] = st.false_discovery_control(d[field].to_numpy())
    return d


def group(p):
    return dict(zip(pkeys, ["IBDverse A", "IBDverse B", "TI epithelium", "Pediatric"]))[p]


gs = list(load("gwas_family").gene.unique())


def pipeline():
    assert "CA2" in gs and len(gs) == 9
    effects = []
    comb = []
    cluster = []
    for g in gs + ["RFLNB", "GSDMB"]:
        a = pd.DataFrame(v.effects(g)["rows"])
        s = a.loc[
            (a.case == "Crohn disease")
            & a.tissue.str.lower().str.startswith("ile")
            & a.cluster.str.startswith("Epithelial")
        ].copy()
        s["gene"] = g
        s["cohort"] = s.key.str.split("__").str[0].map(dict(zip(pkeys, map(group, pkeys))))
        s = s.loc[s.cohort.notna()]
        effects.append(s)
        for _, r in s[s.cluster.eq("Epithelial")].iterrows():
            key = r.key
            m = read(core / "models" / (key + ".de.tsv.gz")).set_index("gene")
            assert np.isclose(m.loc[g, "logFC"], r.effect)
        if g not in gs:
            continue
        # The larger IBDverse panel is prespecified to represent both releases.
        x = s.loc[(s.cluster == "Epithelial") & ~s.cohort.eq("IBDverse B")]
        assert not x.source.duplicated().any()
        up = np.sort(np.r_[np.where(x.effect > 0, x.p / 2, 1 - x.p / 2), 1, 1])[1]
        down = np.sort(np.r_[np.where(x.effect < 0, x.p / 2, 1 - x.p / 2), 1, 1])[1]
        comb.append(
            dict(
                gene=g,
                modelled=len(x),
                positive=int(x.effect.gt(0).sum()),
                direction="unresolved"
                if len(x) < 2 or up == down
                else ("up" if up < down else "down"),
                p=min(1, 4 * min(up, down)),
            )
        )
    save(pd.concat(effects), "genetic_epithelium")
    print(save(adj(comb), "epithelial_replication"))


def full():
    u = read(core / "units.tsv.gz")
    rows = []
    measure = []
    names = []
    kept = []
    for p in pkeys:
        samples = donors(p)
        k = p + "__02.01__Epithelial"
        cov = read(core / "models" / (k + ".design"))
        gene = read(core / "models" / (k + ".gene")).gene
        mat = sp.load_npz(core / "counts" / (p + ".npz")).tocsr()
        z = u.loc[
            (u.p == p) & (u.sid.isin(samples.sid)) & u.cluster.str.startswith("Epithelial")
        ].copy()
        assert np.array_equal(
            z[z.cluster == "Epithelial"].set_index("sid").loc[samples.sid, "dn"], samples.dn
        )
        x = mat[z.id.astype(int).values]
        z["lib"] = x.sum(axis=1).A1
        assert np.array_equal(z["lib"], z["dm"])
        for g in ["CA2", "RFLNB", "NUPR1", "CCL20", "GSDMB"]:
            z[g] = x[:, (gene == g).values].toarray().ravel()
        z = z.loc[z.cluster.ne("Epithelial")].copy()
        w = z.groupby("sid")[["dn", "lib", "CA2", "RFLNB"]].sum().reindex(samples.sid)
        assert np.array_equal(w.dn, samples.dn) and np.array_equal(w.lib, samples.dm)
        q = z.groupby(["dx", "cluster"])[["dn", "lib", "CA2", "RFLNB", "NUPR1"]].sum().reset_index()
        q["cohort"] = group(p)
        measure.append(q)
        for tag, part in [
            ("All", z),
            ("MUC2", z[z.cluster.eq("Epithelial.10")]),
            ("FABP2", z[z.cluster.eq("Epithelial.11")]),
            ("Outside PGC", z[z.cluster.ne("Epithelial.21")]),
        ]:
            t = (
                part.groupby("sid")[["dn", "lib", "CA2", "RFLNB", "NUPR1", "CCL20", "GSDMB"]]
                .sum()
                .reindex(samples.sid, fill_value=0)
                .reset_index()
            )
            assert np.array_equal(t.sid, samples.sid)
            for g in ["CA2", "RFLNB", "NUPR1", "CCL20", "GSDMB"]:
                y = np.log2(1 + 1.0e6 * t[g] / t.lib.clip(lower=1))
                okay = (t.dn >= 20) & (t.lib >= 10000)
                if tag == "All":
                    assert okay.all()
                    kept.extend(
                        [
                            dict(
                                cohort=group(p),
                                gene=g,
                                expression=yi,
                                arm="Ref" if dx == "Ref" else inf or "CD",
                            )
                            for yi, dx, inf in zip(y, samples.dx, samples.inflammation)
                        ]
                    )
                for test in ["CD", "Inflammation", "Uninflamed"]:
                    if test != "CD" and p not in pkeys[:2]:
                        continue
                    ix = okay.copy()
                    X = cov.copy().astype(float)
                    if test == "Inflammation":
                        ix &= samples.dx.ne("Ref")
                        X["case"] = samples.inflammation.eq("inflamed").astype(float)
                    if test == "Uninflamed":
                        ix &= samples.inflammation.eq("uninflamed")
                    a = X[ix].copy()
                    if (
                        a.case.nunique() != 2
                        or a.case.value_counts().min() < 5
                        or y[ix].nunique() < 2
                    ):
                        continue
                    if (
                        np.linalg.matrix_rank(a) != a.shape[1]
                        or np.diag(a.values @ np.linalg.pinv(a.values)).max() > 0.99999
                    ):
                        continue
                    m = sm.OLS(y[ix], a).fit(cov_type="HC3", use_t=True)
                    lo, hi = m.conf_int().loc["case"]
                    if not np.isfinite(m.pvalues["case"]):
                        continue
                    rows.append(
                        dict(
                            tag=tag,
                            cohort=group(p),
                            test=test,
                            gene=g,
                            n_case=int(a.case.sum()),
                            n_ref=len(a) - int(a.case.sum()),
                            beta=m.params["case"],
                            lo=lo,
                            hi=hi,
                            p=m.pvalues["case"],
                        )
                    )
    q = save(adj(rows), "subtype_models")
    save(pd.concat(measure), "count_origin")
    print(q.loc[(q.test == "CD") & q.gene.eq("CA2")].round(5).to_string(index=False))
    print(q.loc[q.test.ne("CD") & q.gene.eq("CA2")].round(5).to_string(index=False))
    return pd.DataFrame(kept)


if __name__ == "__main__":
    pipeline()
    full()
