from rebuild import *
import scipy.stats as st
import statsmodels.api as sm

pair1 = ["CXCL8", "S100A12"]
pair2 = ["CXCL9", "CXCL10"]
excluded = pair1 + pair2
catalog = rd(W / "landscape/catalog.tsv")
datasets = pd.read_pickle(W / "regions/private/extended.pkl")
names = {
    "Skin": ("Lesion", "Other"),
    "Gut": ("Inflamed", "Other"),
    "Synovium": ("Large", "Small"),
    "Renal": ("TI", "Glom"),
    "Lung": None,
}


def z(x):
    return (x - x.mean()) / x.std(ddof=0)


def delta(y, meta, org):
    if org == "Lung":
        return y - y.groupby(meta.who).transform("mean")
    a, b = names[org]
    g = y.groupby([meta.who, meta.site]).mean()
    return g.xs(a, level=1) - g.xs(b, level=1)


def slope(t, name, org, extra=False):
    y = t[name]
    cols = ["Intensity", "Balance"] + (["MNP", "Stroma", "Epithelial", "Lymphoid"] if extra else [])
    X = sm.add_constant(t[cols])
    if org == "Lung":
        m = datasets[org][0]
        d = m.who
        r = sm.WLS(y, X, weights=1 / d.groupby(d).transform("size")).fit(
            cov_type="cluster",
            cov_kwds=dict(groups=d, use_correction=True, df_correction=True),
            use_t=True,
        )
    else:
        r = sm.OLS(y, X).fit(cov_type="HC3", use_t=True)
    for k in cols[:2]:
        lo, hi = r.conf_int().loc[k]
        yield [org, name, k, datasets[org][0].who.nunique(), r.params[k], lo, hi, r.pvalues[k]]


def adjusted(series):
    return st.false_discovery_control(series.fillna(1))


def combine(d):
    rows = []
    for (nm, axis), g in d.groupby(["program", "axis"]):
        m = len(g)
        r = g.beta
        ps = np.where(r > 0, g.p / 2, 1 - g.p / 2)
        for k in [2, 3]:
            if m < k:
                continue
            plus, minus = [min(1, (m - k + 1) * np.sort(t)[k - 1]) for t in (ps, 1 - ps)]
            rows.append(
                [
                    nm,
                    axis,
                    k,
                    m,
                    int((r > 0).sum()),
                    np.median(r),
                    1 if plus < minus else -1,
                    min(1, 2 * min(plus, minus)),
                ]
            )
    u = pd.DataFrame(
        rows, columns="program axis required organs positive median direction p".split()
    )
    u["q"] = u.groupby("required").p.transform(adjusted)
    return u.sort_values(["required", "p"])


def calculate():
    regs = []
    cover = []
    scores = {}
    adj = []
    for k in names:
        m, x = datasets[k]
        assert m.index.equals(x.index)
        x = x.loc[:, x.std() > 0]
        a = z(x)
        if k == "Renal":
            a = x.groupby(m.site).transform(z).dropna(axis=1)
        scores0 = {
            "Intensity": a[excluded].mean(axis=1),
            "Balance": a[pair1].mean(axis=1) - a[pair2].mean(axis=1),
        }
        progs = []
        for r in catalog.itertuples():
            full = [g for g in r.genes.split("|") if g not in excluded]
            gl = [g for g in full if g in a]
            test = len(gl) >= max(4, 2 * len(full) / 3)
            cover.append([k, r.short, len(full), len(gl), test, "|".join(gl)])
            if test:
                progs.append(r.short)
                scores0[r.short] = a[gl].mean(1)
        for block, gene in [
            ("MNP", "TYROBP FCER1G CSF1R AIF1 LST1"),
            ("Epithelial", "KRT8 KRT18 KRT19 EPCAM"),
            ("Stroma", "DCN LUM COL1A1 COL3A1"),
            ("Lymphoid", "TRAC CD3D CD3E CD2"),
        ]:
            gl = a.columns.intersection(gene.split())
            assert len(gl) >= 2
            scores0[block] = a[gl].mean(1)
        # All markers have equal weights after study-level scaling. Remove fixed site means through intercept.
        assert len(scores0) == len(progs) + 6
        t = z(delta(pd.DataFrame(scores0), m, k))
        assert np.isfinite(t).all().all()
        scores[k] = t
        for name in progs:
            regs += list(slope(t, name, k))
            if m.who.nunique() >= 25:
                adj += list(slope(t, name, k, True))
    for idx, U in enumerate([regs, adj]):
        table = pd.DataFrame(U, columns="organ program axis donors beta lo hi p".split())
        table["q"] = adjusted(table.p)
        out(table, ["Regional_associations", "Lineage_adjustment"][idx])
        agg = combine(table)
        out(agg, ["Regional_recurrence", "Adjusted_recurrence"][idx])
        print(len(table), agg.groupby(["required", "axis"]).q.apply(lambda x: sum(x < 0.05)))
        print(
            agg[agg.q < 0.05].groupby(["required", "axis"]).head(4).round(4).to_string(index=False)
        )
    out(
        pd.DataFrame(cover, columns="organ program eligible measured tested genes".split()),
        "Regional_coverage",
    )
    pd.to_pickle(scores, W / "programs/profiles.pkl")


if __name__ == "__main__":
    calculate()
