from branch import *
from multiprocessing import get_context

sysimport = __import__("sys")
sysimport.path.insert(0, str(home / "program_catalog/discovery"))
import transfer as tr
from recovery import gut
from scipy import stats

sets1 = {
    "Vascular": V,
    "Immediate early": E,
    "Cytokine": arms["Cytokine"],
    "Early TF": arms["Early TF"],
    "IFN": arms["IFN"],
    "Cell stress": arms["Stress"],
    "S100": G["PF011"],
    "Cell cycle": G["PF006"],
    "Vascular ECM": G["PF060"],
}
genes = sorted(set(sum([list(v) for v in sets1.values()], [])))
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
        X = pd.read_table(ten.parent / "clinical/data" / f"{k}_rank.tsv.gz", index_col=0).T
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
    x = pd.DataFrame(index=X.index)
    for k, h in sets1.items():
        g = X.columns.intersection(h)
        if len(g) >= 0.8 * len(h):
            x[k] = X[g].mean(1)
    x = x / x.loc[pairs.control].std()
    mats = []
    for when, mat in [
        ("start", x.loc[pairs.control].values),
        ("end", x.loc[pairs.case].values),
        ("change", x.loc[pairs.case].values - x.loc[pairs.control].values),
    ]:
        d = pd.DataFrame(mat, columns=x.columns)
        d["cohort"] = dx
        d["visit"] = when
        d["person"] = range(len(d))
        d["arm"] = np.where(pairs.active, "active", "placebo")
        mats.append(d)
    return pd.concat(mats)


def run():
    u = pd.concat([tissue(dx) for dx in ["UC", "CD", "Sec", "Ixe", "Bro"]])
    save(u, "trial_scores")
    rr = []
    change = []
    for (cohort, arm, visit), q in u.groupby(["cohort", "arm", "visit"]):
        for k in list(sets1)[1:]:
            if k not in q or not q[k].notna().all() or not q.Vascular.notna().all():
                continue
            r, p = st.spearmanr(q.Vascular, q[k])
            rr.append(dict(cohort=cohort, arm=arm, visit=visit, program=k, n=len(q), r=r, p=p))
        for k in sets1:
            if k not in q or visit != "change" or not q[k].notna().all():
                continue
            fit = st.ttest_1samp(q[k], 0)
            lo, hi = fit.confidence_interval()
            change.append(
                dict(
                    cohort=cohort,
                    arm=arm,
                    program=k,
                    n=len(q),
                    mean=q[k].mean(),
                    lo=lo,
                    hi=hi,
                    p=fit.pvalue,
                )
            )
    rr = bh(pd.DataFrame(rr))
    save(rr, "trial_corr")
    change = bh(pd.DataFrame(change))
    save(change, "tx_change")
    print(rr.query('visit=="change" and program=="Immediate early"').to_string(index=False))
    print(
        change.query(
            'arm=="active" and program in ["Immediate early","Vascular","Cytokine","Early TF"]'
        ).to_string(index=False)
    )
    rlist = []
    for (visit, k), b in rr.query('arm=="active"').groupby(["visit", "program"]):
        if len(b) < 3:
            continue
        r, lo, hi, p, tau = meta(b.r.values, b.n.values - 2)
        rlist.append(
            dict(
                visit=visit, program=k, sources=len(b), n=b.n.sum(), r=r, lo=lo, hi=hi, p=p, tau=tau
            )
        )
    if len(rlist):
        f = bh(pd.DataFrame(rlist))
        save(f, "tx_meta")
        print(f.query('visit=="change"'))


if __name__ == "__main__":
    run()
