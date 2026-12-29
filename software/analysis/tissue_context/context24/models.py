from counts24 import *
from scipy import stats
import statsmodels.api as sm

tf = pd.read_table(W / "cellstate/dorothea_hs.tsv").query("confidence in ['A','B']")
tf = tf[tf.tf.ne(tf.target)].drop_duplicates(["tf", "target"])
sig = (
    pd.read_table(W / "cells23/public/Cell23_genes.tsv")
    .set_index("signature")
    .genes.str.split("|")
    .to_dict()
)
exclude = set(sum(sig.values(), [])) | set(
    ["TRDC", "GZMK", "CCR6", "FOLR2", "CD163", "IL6", "C1QA", "WNT2B"]
)


def risk():
    g = pd.read_pickle(Q / "genetics.pkl")
    k = g.cell_class
    l = g.cell_label.fillna("")
    g = g[
        (k.eq("Myeloid") & l.str.contains("Macrophage"))
        | (k.eq("Mesenchymal") & l.str.contains("fibroblast", case=False))
        | k.eq("Plasma")
        | (k.eq("T") & l.str.contains("CD4"))
    ]
    return g.sort_values("h4", ascending=False).drop_duplicates(["cell_class", "gene"])


def twosided(a):
    t = stats.ttest_1samp(a, 0, axis=0)
    return a.mean(), *t.confidence_interval(), t.pvalue


def fit(z, y):
    x = pd.get_dummies(z[["site", "diagnosis"]], dtype=float, drop_first=True)
    x["recovered"] = z.history.eq("IN").astype(float)
    x = sm.add_constant(x, has_constant="add")
    assert len(z) == len(y)
    if len(x) < x.shape[1] + 4 or np.linalg.matrix_rank(x) != x.shape[1]:
        return np.nan
    # Compute all separate participant-clustered WLS models together with CR1 finite-sample correction.
    w = 1 / z.groupby("donor").donor.transform("size")
    mat = pd.DataFrame(
        np.linalg.inv((x.T * w.to_numpy()) @ x) @ x.T.values * w.to_numpy(),
        index=x.columns,
        columns=x.index,
    )
    beta = mat @ y
    u = y - x @ beta
    s = u.mul(mat.loc["recovered"], axis=0).groupby(z.donor).sum()
    d = len(s)
    se = np.sqrt((s**2).sum() * d / (d - 1) * (len(x) - 1) / (len(x) - x.shape[1]))
    h = beta.loc["recovered"]
    p = 2 * stats.t.sf(abs(h / se), d - 1)
    width = se * stats.t.ppf(0.975, d - 1)
    return h, h - width, h + width, p


def run():
    g = risk()
    raw = pd.read_pickle(Q / "raw.pkl")
    mat = []
    pub = []
    network = []
    link = []
    data = {}
    for k in groups:
        cellclass = {
            "IgG plasma": "Plasma",
            "C1Q Mac": "Myeloid",
            "CCR6 T": "T",
            "WNT2B Fib": "Mesenchymal",
            "IL6 Fib": "Mesenchymal",
        }[k]
        h = g[g.cell_class.eq(cellclass)]
        a = raw[(raw.subtype == k) & (raw.arm == "case") & (raw.n >= 20)].copy()
        meta = a.iloc[:, -10:].copy()
        x = a.iloc[:, :-10]
        x = x.loc[:, x.gt(0).mean() >= 0.2]
        x = np.log2(1 + 1e6 * x.div(meta.depth, axis=0))
        x = x.loc[:, x.std() > 1e-3]
        z = (x - x.mean()) / x.std()
        scores = {}
        for f, d in tf.groupby("tf"):
            y = d[d.target.isin(x) & ~d.target.isin(exclude)]
            if len(y) < 8 or len(y) < 0.25 * len(d):
                continue
            w = y.set_index("target").mor
            scores[f] = (z[w.index] @ w) / len(w)
            network.append(
                [
                    k,
                    f,
                    len(w),
                    len(d),
                    "|".join((("+" if n > 0 else "-") + gene) for gene, n in w.items()),
                ]
            )
        t = pd.DataFrame(scores)
        t = (t - t.mean()) / t.std()
        t.columns = "TF@" + t.columns
        for row in h.itertuples():
            if row.gene in x:
                t["Cis@" + row.gene] = x[row.gene]
            link.append(
                [
                    k,
                    row.gene,
                    row.trait,
                    row.cell_label,
                    row.h4,
                    row.gwas_p,
                    row.gwas_lead,
                    row.qtl_lead,
                    int(row.gene in x),
                ]
            )
        for term in [
            "IFN",
            "Chemokine",
            "T17",
            "Inflammatory",
            "Residency",
            "Niche",
            "Complement",
            "IgG",
            "IgA",
        ]:
            gg = [j for j in sig[term] if j in a]
            t["Set@" + term] = np.log2(1 + 1e6 * a[gg].div(meta.depth, axis=0)).mean(1)
        meta["idx"] = meta.index
        p = meta[meta.treatment == "Pre"].merge(
            meta[meta.treatment == "Post"],
            on=["donor", "site", "diagnosis"],
            suffixes=["", "2"],
            validate="1:1",
        )
        p["history"] = p.inflammation.str[0] + p.inflammation2.str[0]
        b = t.loc[p.idx].set_axis(p.index)
        e = t.loc[p.idx2].set_axis(p.index)
        print(k, len(a), t.shape, p.groupby("history").donor.nunique().to_dict())
        data[k] = (p, b, e)

        def add(label, u, est):
            if type(est) != tuple:
                return
            for key, beta, lo, hi, pv in zip(t.columns, *est):
                if not np.isfinite(pv) or hi - lo < 1e-8:
                    continue
                kind, f = key.split("@")
                pub.append([k, kind, f, label, len(u), u.donor.nunique(), beta, lo, hi, pv])

        for history, q in p.groupby("history"):
            if q.donor.nunique() >= 6:
                add("Paired " + history, q, twosided((e - b).loc[q.index].groupby(q.donor).mean()))
        for other in ["II", "NN"]:
            q = p[p.history.isin(["IN", other])]
            if q.history.nunique() != 2 or q.groupby("history").donor.nunique().min() < 6:
                continue
            add("Change IN vs " + other, q, fit(q, (e - b).loc[q.index]))
            add("Follow IN vs " + other, q, fit(q, e.loc[q.index]))
    save(pd.DataFrame(network, columns="subtype factor used total targets".split()), "network")
    save(
        pd.DataFrame(
            link,
            columns="subtype gene trait context H4 gwas_p gwas_lead qtl_lead expressed".split(),
        ),
        "risk",
    )
    a = save(
        pd.DataFrame(pub, columns="subtype kind signal contrast pairs people beta lo hi p".split()),
        "effects",
        ["kind", "contrast"],
    )
    print(a.query("q<.05").groupby(["kind", "contrast"]).size())
    print(
        a.query("q<.05 and kind!='Set'")
        .sort_values("p")
        .groupby(["kind", "contrast"])
        .head(8)
        .round(4)
        .to_string(index=False)
    )
    pd.to_pickle(data, Q / "scores.pkl")


if __name__ == "__main__":
    run()
