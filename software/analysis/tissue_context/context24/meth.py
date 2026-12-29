from models import *


def run():
    a, m, e = pd.read_pickle(Q / "meth.pkl")
    paired = set(a.loc[a.group == "UC_FU", "unit"])
    ct_test = np.random.default_rng(522).choice(
        a[a.group == "NotIBD"].index.to_list(), 30, replace=False
    )
    train = a[(~a.unit.isin(paired)) & (~a.index.isin(ct_test))]
    pre = a[a.unit.isin(paired) & (a.group == "UC_Base")].sort_values("unit")
    post = a[a.unit.isin(paired) & (a.group == "UC_FU")].sort_values("unit")
    assert (
        pre.unit.to_list() == post.unit.to_list()
        and len(pre) == 73
        and len(train) == 193
        and train.unit.is_unique
    )
    X = pd.DataFrame(
        dict(
            intercept=1,
            uc=a.group.ne("NotIBD").astype(float),
            female=a.gender.eq("Female").astype(float),
            age=a.age.astype(float),
            caucasian=a.race.eq("Caucasian").astype(float),
        )
    )
    X = X.join(
        pd.get_dummies(
            a.index.str.split("_").str[-1], prefix="pos", drop_first=True, dtype=float
        ).set_axis(a.index)
    ).join(
        pd.get_dummies(a.index.str[:6], prefix="block", drop_first=True, dtype=float).set_axis(
            a.index
        )
    )
    assert np.linalg.matrix_rank(X.loc[train.index]) == X.shape[1]
    week = post["time point"].str.extract(r"(\d+)wk")[0].astype(int).to_numpy()
    nets = pd.read_table(O / "Context24_network.tsv")
    rows = []
    setup = []
    priv = {}
    panels = {("All", "Set", n): g for n, g in sig.items()}
    for row in nets.itertuples():
        panels[row.subtype, "TF", row.factor] = [x[1:] for x in row.targets.split("|")]
    for g in risk().gene.unique():
        panels["All", "Cis", g] = [g]
    for region in ["TSS", "body_other"]:
        ei = e[e.region == region]
        values = m[ei.index]
        mu = values.loc[train.index].mean()
        sd = values.loc[train.index].std().clip(lower=0.01)
        zz = (values - mu) / sd
        coeff = pd.DataFrame(
            np.linalg.lstsq(X.loc[train.index], zz.loc[train.index], rcond=None)[0],
            index=X.columns,
            columns=zz.columns,
        )
        residual = zz - X.drop(columns="uc") @ coeff.drop(index="uc")
        keep = {}
        for key, genes in panels.items():
            group, kind, label = key
            g = ei[ei.symbol.isin(genes)]
            ng = g.symbol.nunique()
            if ng < dict(TF=5, Set=2, Cis=1)[kind]:
                continue
            v = coeff.loc["uc", g.index] / g.symbol.map(g.symbol.value_counts())
            r = residual[g.index] @ v
            score = (r - r.loc[train.index].mean()) / r.loc[train.index].std(ddof=0)
            keep[key] = score
            setup.append(
                [group, kind, label, region, ng, len(g), "|".join(sorted(g.symbol.unique()))]
            )
        y = pd.DataFrame(keep)
        u = y.loc[pre.index].reset_index(drop=True)
        v = y.loc[post.index].reset_index(drop=True)
        c = y.loc[ct_test].reset_index(drop=True)
        priv[region] = (y, coeff, pre, post, ct_test)
        for scope, idx in [("All", np.ones(len(u), bool)), ("Week 52", week == 52)]:
            for time, d in [("Baseline", u), ("Follow", v), ("Change", v - u)]:
                b = d.loc[idx]
                if time == "Change":
                    est = twosided(b)
                else:
                    h = stats.ttest_ind(b, c, equal_var=False)
                    est = b.mean() - c.mean(), *h.confidence_interval(), h.pvalue
                for key, beta, lo, hi, pval in zip(b.columns, *est):
                    rows.append(
                        [
                            *key,
                            region,
                            scope,
                            time,
                            len(b),
                            0 if time == "Change" else len(c),
                            beta,
                            lo,
                            hi,
                            pval,
                        ]
                    )
    t = save(
        pd.DataFrame(
            rows,
            columns="subtype kind signal region scope contrast cases controls beta lo hi p".split(),
        ),
        "methyl",
        ["scope", "kind", "contrast"],
    )
    save(
        pd.DataFrame(setup, columns="subtype kind signal region genes sites symbols".split()),
        "CpGs",
    )
    pd.to_pickle(priv, Q / "methfit.pkl")
    print(
        t.query(
            "scope=='All' and (signal in ('TNFRSF4','CCL20','T17','Complement','Niche','Residency','Inflammatory') or (signal=='STAT1' and subtype=='CCR6 T'))"
        )
        .round(3)
        .to_string(index=False)
    )


if __name__ == "__main__":
    run()
