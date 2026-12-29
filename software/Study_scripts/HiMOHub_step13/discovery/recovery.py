"""Revisit the disease-associated signatures in longitudinal tissue series."""

from transfer import *

sys.path.insert(0, str(root / "clinical"))
import gut_tx as gut

gut.genes = {"all": genes}
gut.sgn = {"all": 1}


def tissue(dx):
    if dx in ["UC", "CD"]:
        a, b = {"UC": ["A16", "A15"], "CD": ["A258", "A259"]}[dx]
        X = None
        if dx == "UC":
            parts = []
            for start in range(0, len(genes), 400):
                gut.genes = {"all": genes[start : start + 400]}
                parts.append(gut.matrix(dx))
            X = pd.concat(parts, axis=1)
            gut.genes = {"all": genes}
        else:
            X = gut.matrix(dx)
        pairs = (
            gut.members[gut.members.model.isin([a, b])]
            .pivot(index=["model", "pair"], columns="arm", values="sid")
            .reset_index()
        )
        pairs["active"] = pairs.model == a
    else:
        options = {
            "Sec": ["201827", "Secukinumab", "84"],
            "Ixe": ["178228", "Ixekizumab", "28"],
            "Bro": ["268958", "Brodalumab", "84"],
        }
        k, drug, t = options[dx]
        X = pd.read_table(A.parent / "clinical/data" / f"{k}_rank.tsv.gz", index_col=0).T
        d = read(gut.D / "series_pairs.tsv")
        pairs = (
            d[
                d.series.isin(
                    [
                        "GSE" + k + "_" + treatment + "_" + t
                        for treatment in ([drug, "Placebo"] if dx == "Sec" else [drug])
                    ]
                )
            ]
            .copy()
            .rename(columns={"L0": "control", "Lt": "case"})
        )
        pairs["active"] = pairs.series.str.contains(drug)
    assert len(pairs) > 0 and pairs.control.is_unique and pairs.case.is_unique
    X = X.loc[:, X.columns.isin(genes)].copy()
    std = X.loc[pairs.control].std()
    X = X.loc[:, std.gt(1e-6)]
    X = (X - X.loc[pairs.control].mean()) / std[X.columns]
    W = np.array([X.columns.isin(v) for v in gs.values()], float)
    ok = W.sum(1) >= 0.8 * np.array([len(v) for v in gs.values()])
    Z = pd.DataFrame(X.values @ W.T / np.maximum(W.sum(1), 1), columns=list(gs), index=X.index)
    mask = ok & Z.loc[pairs.control].std().gt(1e-6)
    Z = Z.loc[:, mask] / Z.loc[pairs.control, mask].std()
    change = Z.loc[pairs.case].values - Z.loc[pairs.control].values
    rows = []
    for test in ["active", "controlled"]:
        x = change[pairs.active]
        y = change[~pairs.active]
        if test == "active":
            r = st.ttest_1samp(x, 0)
            effect = x.mean(0)
        elif len(y):
            r = st.ttest_ind(x, y, equal_var=False)
            effect = x.mean(0) - y.mean(0)
        else:
            continue
        l, h = r.confidence_interval()
        rows.append(
            pd.DataFrame(
                dict(
                    family=Z.columns,
                    name=[names[k] for k in Z.columns],
                    dx=dx,
                    test=test,
                    n=len(x),
                    n0=(0 if test == "active" else len(y)),
                    effect=effect,
                    lo=l,
                    hi=h,
                    p=r.pvalue,
                )
            )
        )
    return pd.concat(rows)


if __name__ == "__main__":
    t = pd.concat([tissue(dx) for dx in ["UC", "CD", "Sec", "Ixe", "Bro"]])
    t["q"] = t.groupby("test").p.transform(adj)
    put(t, "trial.tsv")
    print(t.groupby(["test", "dx"]).agg({"n": "max", "n0": "max", "q": "size"}))
    print(
        t[t.family.isin(["PF068", "PF060", "PF044", "PF019", "PF030"])][
            ["family", "dx", "test", "effect", "p", "q"]
        ]
        .round(6)
        .to_string(index=False)
    )
