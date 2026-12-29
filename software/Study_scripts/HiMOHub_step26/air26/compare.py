"""Separate early gains from persistent deficits within randomized trial."""

from analysis import *
import itertools


def opposing(c, f, F, p, P):
    rows = []
    freq = []
    zsets = []
    for left, right in itertools.combinations(
        [
            "Basal keratins",
            "Steroid response",
            "Type 2 trio",
            "Mast cell RNA",
            "Goblet secretion",
            "External axis",
        ],
        2,
    ):
        a, b = F - f, P - p
        x = a[left] - a[right]
        y = b[left] - b[right]
        rows.append([left, right, *test(x, y)])
        for direction, s in [("Forward", 1), ("Reverse", -1)]:
            k = ((s * a[left] > 0) & (s * a[right] < 0)).sum()
            l = ((s * b[left] > 0) & (s * b[right] < 0)).sum()
            table = [[k, len(a) - k], [l, len(b) - l]]
            h = stats.fisher_exact(table)
            freq.append(
                [left, right, direction, k, len(a), l, len(b), k / len(a) - l / len(b), h.pvalue]
            )
    x = save(
        pd.DataFrame(rows, columns="first second n1 n2 beta lo hi p".split()), "separation", []
    )
    y = save(
        pd.DataFrame(
            freq, columns="first second direction active active_n placebo placebo_n delta p".split()
        ),
        "opposing",
        [],
    )
    print(x.query("first=='Basal keratins'").round(6).to_string(index=False))
    print(y.iloc[2:4].round(4).to_string(index=False))


def outside(m, y, groups):
    rows = []
    for (study, site), s in m[m.study != "GSE4302"].groupby(["study", "site"]):
        pairs = [(state, "Healthy") for state in s.state.unique() if state != "Healthy"]
        if study == "GSE179156":
            pairs.append(("On ICS", "Off ICS"))
        for state, ref in pairs:
            a = y.loc[s.index[s.state == state]]
            b = y.loc[s.index[s.state == ref]]
            for k in y:
                if groups[k] == "Transfer":
                    continue
                rows.append([study, site, state, ref, groups[k], k, *test(a[k], b[k])])
    x = save(
        pd.DataFrame(
            rows, columns="study site group reference family feature n1 n2 beta lo hi p".split()
        ),
        "airways",
        ["family"],
    )
    print(
        x.query("feature=='Basal keratins' or (feature=='Type 2 trio' and study=='GSE179156')")
        .round(4)
        .to_string(index=False)
    )
    pairs = []
    for study, site1, site2 in [
        ("GSE41861", "Nasal", "Bronchial"),
        ("GSE64913", "Central", "Peripheral"),
    ]:
        s = m[m.study == study]
        for group in s.state.unique():

            def tab(u):
                a = s[(s.state == group) & (s.site == u)]
                return y.loc[a.index].set_axis(a.key)

            a, b = tab(site1), tab(site2)
            ix = a.index.intersection(b.index)
            if len(ix) < 6:
                continue
            for k in y:
                if groups[k] == "Transfer":
                    continue
                t = stats.pearsonr(a.loc[ix, k], b.loc[ix, k])
                pairs.append(
                    [
                        study,
                        site1,
                        site2,
                        group,
                        groups[k],
                        k,
                        len(ix),
                        t.statistic,
                        *t.confidence_interval(),
                        t.pvalue,
                    ]
                )
    x = save(
        pd.DataFrame(
            pairs, columns="study site1 site2 group family feature pairs r lo hi p".split()
        ),
        "paired",
        ["family"],
    )
    print(
        x.query("group!='Healthy' and family=='Panel'")
        .sort_values("p")
        .head(8)
        .round(4)
        .to_string(index=False)
    )


def trialgenes():
    m, z = data()
    keys = read("panels").query("family!='Atlas'")
    mapping = {}
    for c in keys.itertuples():
        for v in c.genes.split(", "):
            mapping.setdefault(v, c.feature)
    a = m[m.study == "GSE4302"]

    def sub(k, h=None):
        t = a[a.state.eq(k)]
        if h:
            t = t[t.arm.eq(h)]
        return z.loc[t.index, list(mapping)].set_axis(t.key)

    c = sub("Healthy")
    F = sub("Fluticasone")
    P = sub("Placebo")
    f = sub("Baseline", "Fluticasone").loc[F.index]
    p = sub("Baseline", "Placebo").loc[P.index]
    x = {
        "Trial baseline": (pd.concat([f, p]), c),
        "Active baseline": (f, c),
        "Active week 1": (F, c),
        "Active change": (F - f, None),
        "Placebo change": (P - p, None),
        "Treatment contrast": (F - f, P - p),
    }
    rows = []
    for contrast, (u, v) in x.items():
        for k in u:
            rows.append([contrast, mapping[k], k, *test(u[k], v[k] if v is not None else None)])
    d = save(
        pd.DataFrame(rows, columns="contrast feature gene n1 n2 beta lo hi p".split()),
        "genes",
        ["contrast"],
    )
    print(
        d.query(
            "contrast in ['Treatment contrast','Active week 1'] and (gene in ['KRT5','KRT15','KRT19','MUC5B','BPIFA1'] or q<.01)"
        )
        .sort_values("p")
        .head(24)
        .round(4)
        .to_string(index=False)
    )


def conditional(c, f, F, p, P):
    import statsmodels.api as sm

    rows = []
    for k in F:
        x = pd.concat([f, p])
        y = pd.concat([F, P])
        a = np.r_[np.ones(len(F)), np.zeros(len(P))]
        Z = sm.OLS(y[k].values, np.c_[np.ones(len(x)), a, x[k]]).fit(cov_type="HC3", use_t=True)
        rows.append([k, Z.params[1], *Z.conf_int()[1], Z.pvalues[1]])
    x = save(pd.DataFrame(rows, columns="feature beta lo hi p".split()), "baseline", [])
    print(x.sort_values("p").round(5).head(6))


if __name__ == "__main__":
    a = pd.read_pickle(Q / "trial.pkl")
    opposing(*a)
    outside(*pd.read_pickle(Q / "scores.pkl"))
    trialgenes()
    conditional(*a)
