from paired14 import *
from scipy.stats import false_discovery_control as bh
import json

X, P, G, U, C = pickle.load(open("paired14.pkl", "rb"))
panel, sel = pickle.load(open("pairs.pkl", "rb"))


def save(frame, name):
    frame.to_csv(name + ".tsv", index=False, sep="\t", float_format="%.10g")


def name(g):
    return (
        "CHI3L2-associated response"
        if g == "PF036"
        else (book.loc[g, "name"] if g in book.index else g)
    )


def output(d, f, groups=None):
    y = pd.concat(d, ignore_index=True)
    y["q"] = bh(y.p.values) if not groups else y.groupby(groups).p.transform(lambda p: bh(p))
    y = y.sort_values("q")
    save(y, f)
    return y


def test(x, y=None, **add):
    if y is not None:
        x = x[x.columns.intersection(y.columns)]
        y = y[x.columns]
    r = (
        stats.ttest_1samp(x.values, 0)
        if y is None
        else stats.ttest_ind(x.values, y.values, equal_var=False)
    )
    lo, hi = r.confidence_interval()
    ef = x.mean() if y is None else x.mean() - y.mean()
    return pd.DataFrame(
        dict(
            **add,
            n=len(x),
            ref=0 if y is None else len(y),
            feature=[name(z) for z in x.columns],
            effect=ef.values,
            lo=lo,
            hi=hi,
            p=r.pvalue,
        )
    )


def gene_delta(k):
    v = read("work/" + k + ".rank.tsv").set_index("gene")
    b = a[a.model == k]
    y = []
    for arm in ["control", "case"]:
        z = b[b.arm == arm]
        y.append(v.T.loc[z.sid].set_axis(z.pair))
    assert y[0].index.is_unique and set(y[0].index) == set(y[1].index)
    return y[1] - y[0]


def dd(d, t, w):
    return X[d, t, w] - X[d, t, 0]


def dg(d, t, w):
    return G[d, t, w] - G[d, t, 0]


Y = [1 - P[d, "skin", 12] / P[d, "skin", 0] for d in arms]
codes = ["A1049", "A1050", "A1051"]
Ext = [gene_delta(k) for k in codes]
Resp = [sel[k].reindex(v.index) for k, v in zip(codes, Ext)]
focal = "PF036"
fn = name(focal)
ALL = U[focal]
CH = "CHI3L2"


def calc():
    st = []
    bi = []
    co = []
    gene = []
    for w in times:
        for d in arms:
            for t in ["skin", "blood"]:
                st.append(test(dd(d, t, w), drug=d, week=w, tissue=t))
                gene.append(test(dg(d, t, w)[ALL], drug=d, week=w, tissue=t))
            dif = dd(d, "skin", w) - dd(d, "blood", w)
            di = test(dif, drug=d, week=w)
            bi.append(di)
            gene.append(
                test(
                    dg(d, "skin", w)[ALL] - dg(d, "blood", w)[ALL],
                    drug=d,
                    week=w,
                    tissue="skin minus blood",
                )
            )
        u, v = bi[-2:]
        rep = u[["week", "feature"]].copy()
        p1, p2 = [np.where(t.effect > 0, t.p / 2, 1 - t.p / 2) for t in (u, v)]
        rep["effect_A"] = u.effect
        rep["effect_U"] = v.effect
        rep["p"] = np.minimum(1, 2 * np.minimum(np.maximum(p1, p2), np.maximum(1 - p1, 1 - p2)))
        co.append(rep)
    g = output(gene, "member_change")
    x = output(st, "tissue_change")
    z = output(bi, "tissue_gap")
    r = output(co, "replication")
    print("replicated", r[r.q < 0.05].groupby("week").size(), r[r.q < 0.05].feature.tolist())
    print(g[(g.feature == CH) & g.tissue.str.contains("minus")].to_string(index=False))
    print(r[r.feature == fn])
    print(r.head())


def ranked(x):
    x = stats.rankdata(x, axis=0)
    return (x - x.mean(axis=0)) / len(x)


def normal(z):
    return z / np.linalg.norm(z, axis=0)


N = 99999


def cor(xx, y, **add):
    keys = sorted(set.intersection(*(set(t) for t in xx)))
    assert all(v.index.equals(t.index) for v, t in zip(xx, y))
    v = [ranked(z) for z in y]
    w = np.concatenate(v)
    V = normal(np.vstack([ranked(z[keys].values) for z in xx]))
    b = normal(w)
    r = b @ V
    rng = np.random.default_rng(4213)
    count = np.zeros(len(r), int)
    for j in range(0, N, 10000):
        d = min(10000, N - j)
        perm = np.concatenate(
            [rng.permuted(np.broadcast_to(z, (d, len(z))), axis=1) for z in v], axis=1
        ) / np.linalg.norm(w)
        count += (np.abs(perm @ V) >= np.abs(r) - 1.0e-10).sum(axis=0)
    return pd.DataFrame(
        dict(**add, n=len(b), feature=[name(z) for z in keys], r=r, p=(1 + count) / (1 + N))
    )


def corr():
    assoc = []
    diff = []
    external = []
    genes = []
    points = []
    for w in times:
        for t in ["skin", "blood"]:
            methods = [dd(d, t, w) for d in arms]
            assoc.append(cor(methods, Y, tissue=t, week=w))
            gg = [dg(d, t, w)[ALL] for d in arms]
            genes.append(cor(gg, Y, tissue=t, week=w))
            if w == 12:
                for d, x, y, g in zip(arms, methods, Y, gg):
                    points.append(
                        pd.DataFrame(
                            dict(
                                drug=d,
                                tissue=t,
                                change=x[focal].values,
                                CHI3L2=g[CH].values,
                                PASI_improvement=100 * y.values,
                                IFN=x.PF004.values,
                                mitotic=x.PF006.values,
                            )
                        )
                    )
        # Paired differences in correlation, accounting for treatment strata with one jackknife omission at a time.
        for layer in ["program", "member"]:
            vv = [
                [
                    [dd(d, t, w) if layer == "program" else dg(d, t, w)[ALL] for d in arms]
                    for t in ["skin", "blood"]
                ]
            ][0]

            def est(k=-1, i=-1):
                def cut(lst):
                    return [
                        ranked(x.drop(x.index[i]).values if j == k else x.values)
                        for j, x in enumerate(lst)
                    ]

                y = normal(np.concatenate(cut(Y)))
                return y @ (normal(np.vstack(cut(vv[0]))) - normal(np.vstack(cut(vv[1]))))

            point = est()
            se = np.sqrt(
                sum(
                    (len(y) - 1) * np.var(np.vstack([est(j, i) for i in range(len(y))]), axis=0)
                    for j, y in enumerate(Y)
                )
            )
            rad = stats.t.ppf(0.975, 58) * se
            diff.append(
                pd.DataFrame(
                    dict(
                        layer=layer,
                        week=w,
                        feature=[name(g) for g in vv[0][0].columns],
                        n=60,
                        effect=point,
                        lo=point - rad,
                        hi=point + rad,
                        p=2 * stats.t.sf(abs(point / se), 58),
                    )
                )
            )
    a = output(assoc, "clinical")
    g = output(genes, "clinical_members")
    d = output(diff, "clinical_gap", "layer")
    for table in [a, g, d]:
        print(table.loc[table.feature.isin([fn, CH])].to_string(index=False))
    print("clinical lead", a.head())
    extm = [z[[t for t in ALL if t in z]] for z in Ext]
    x = output([cor(extm, Resp, project="GSE117239")], "extension_members")
    y = output(
        [
            cor(
                [panel[k][2].reindex(v.index) for k, v in zip(codes, Ext)],
                Resp,
                project="GSE117239",
            )
        ],
        "extension_programs",
    )
    print(x.head(), y.head())
    save(pd.concat(points, ignore_index=True), "discovery_dots")
    save(
        pd.concat(
            [
                pd.DataFrame(
                    dict(
                        drug=m.at[k, "drug"],
                        response=u.values,
                        CHI3L2=v[CH].values,
                        change=panel[k][2].loc[v.index, focal].values,
                    )
                )
                for k, v, u in zip(codes, Ext, Resp)
            ]
        ),
        "external_dots",
    )


def ext():
    groups = [
        "A1049",
        "A1050",
        "A1051",
        "A1073",
        "A1074",
        "A1109",
        "A1110",
        "B122",
        "B123",
        "B124",
        "A16",
        "A15",
        "A258",
        "A259",
    ]
    x = {k: gene_delta(k) for k in groups}
    out = []
    control = []
    mat = []
    co = []
    for k, v in x.items():
        a1 = dict(
            model=k,
            project=m.at[k, "project"],
            site=m.at[k, "tissue"],
            drug=m.at[k, "drug"],
            visit=m.at[k, "visit"],
        )
        out.append(test(v[[g for g in ALL if g in v]], **a1))
        for h in ["PF060", "PF079"]:
            if h in panel[k][-1]:
                z = panel[k][-1].loc[v.index, h]
                rr = stats.spearmanr(z, v[CH])
                co.append(
                    pd.DataFrame(
                        dict(**a1, n=len(z), feature=name(h), r=rr.statistic, p=rr.pvalue),
                        index=[0],
                    )
                )
    for k, j in [("A1073", "A1074"), ("A1109", "A1110"), ("A16", "A15"), ("A258", "A259")]:
        control.append(
            test(
                x[k][[g for g in ALL if g in x[k]]],
                x[j],
                model=k,
                project=m.at[k, "project"],
                site=m.at[k, "tissue"],
                drug=m.at[k, "drug"],
                visit=m.at[k, "visit"],
            )
        )
    x = output(out, "external_changes")
    c = output(control, "controlled_changes")
    r = output(co, "matrix_link")
    print("placebo", c[c.feature == CH].to_string(index=False))
    print("matrix", r.head(7).to_string(index=False))
    t = read("../../program_catalog/discovery/gene_recurrence.tsv")
    save(t[t.gene == CH], "recurrent")


if __name__ == "__main__":
    calc()
    corr()
    ext()
