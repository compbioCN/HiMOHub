"""Decompose the between-vessel correlation difference using measured heavy chains."""

from paired import *

d, a, b, u, v = pd.read_pickle(Q / "paired.pkl")


def chains():
    x = pd.read_pickle(W / "cells23/private/282122.pkl")
    assert len(x) == 746981
    g = ["IGHG1", "IGHG2", "IGHG3", "IGHG4"]
    x = x.loc[x.lineage.eq("Plasma") & x.arm.eq("case")].copy()
    total = x[g + ["IGHA1", "IGHA2", "IGHM", "IGHD", "IGHE"]].sum(1)
    dec = (total >= 3) & (x[g].sum(1) >= total * 0.8)
    y = x[g].ge(0.8 * total, axis=0).mul(dec, axis=0).astype(int)
    y["Mixed"] = dec.astype(int) - y.sum(1)
    assert y.Mixed.min() >= 0
    for k in g:
        y[k + " UMI"] = x[k]
    y["Depth"] = x.depth
    y["N"] = 1
    for col in ["donor", "site", "treatment"]:
        y[col] = x[col].astype(str)
    w = y.groupby(["donor", "site", "treatment"]).sum()
    targets = g + ["Mixed"]
    z = w[targets].div(w.N, axis=0) * 100
    for k in g:
        z[k + " RNA"] = np.log2(1 + w[k + " UMI"] / w.Depth * 1e6)
    z["Heavy"] = z[targets].sum(1)

    def align(t):
        return d[["donor", "site"]].join(z.xs(t, level="treatment"), on=["donor", "site"])[
            z.columns
        ]

    start = align("Pre")
    end = align("Post")
    np.testing.assert_allclose(a.Heavy, start.Heavy)
    np.testing.assert_allclose(b.Heavy, end.Heavy)
    change = (end - start).groupby(d.donor).mean()
    change["IgG"] = (v - u).IgG
    for j in ["IGHG2 group", "IGHG3 group"]:
        change[j] = (v - u)[j]
    rows = []
    si = samples(len(change))
    for src, tgt, parts in [
        ("Heavy chain", "Heavy", targets),
        ("Named clusters", "IgG", ["IGHG2 group", "IGHG3 group"]),
    ]:
        for prog in ["Adhesion", "VCAM1", "SELE", "ICAM1", "SELP"]:
            key = ["CA4 | " + prog, "Venous | " + prog]
            ec = norm((v - u)[key].values[si])
            values = change[parts].values[si]
            s = values - values.mean(axis=1, keepdims=True)
            gtot = np.sqrt(np.sum(s.sum(2) ** 2, axis=1))
            impact = (ec[:, :, 0] - ec[:, :, 1])[:, None, :] @ s / gtot[:, None, None]
            impact = impact[:, 0, :]
            link = ec.transpose(0, 2, 1) @ norm(values)
            for term, mat in [
                ("Contribution", impact),
                ("CA4", link[:, 0, :]),
                ("Venous", link[:, 1, :]),
                ("Difference", link[:, 0, :] - link[:, 1, :]),
            ]:
                for q in results(mat, parts):
                    rows.append(
                        dict(
                            study="GSE282122",
                            people=len(change),
                            sites=len(d),
                            definition=src,
                            program=prog,
                            measure=term,
                            **q,
                        )
                    )
            np.testing.assert_allclose(
                impact.sum(1),
                ((ec[:, :, 0] - ec[:, :, 1]) * norm(change[[tgt]].values[si])[:, :, 0]).sum(1),
                atol=1e-8,
            )
    pd.to_pickle((start, end, change), Q / "chains.pkl")
    r = write("chains", rows, ["program", "definition", "measure"])
    print(
        r[(r.program == "Adhesion") & (r.measure.isin(["Contribution", "Difference"]))]
        .iloc[:, 5:]
        .round(4)
        .to_string(index=False)
    )


def nested():
    # Subtract each person's mean over the same matched sites, then resample people.
    use = d.groupby("donor").site.transform("size") > 1
    g = d.loc[use].donor
    out = []
    for label in ["Adhesion", "Arrest", "Rolling", "VCAM1", "SELE"]:
        h = (b - a).loc[use, ["CA4 | " + label, "Venous | " + label, "IgG", "IL1B"]]
        q = h - h.groupby(g).transform("mean")
        cov = np.array([j.values.T @ j.values / len(j) for _, j in q.groupby(g)])
        ix = samples(len(cov))
        c = cov[ix].mean(1)
        scale = np.sqrt(c.diagonal(axis1=1, axis2=2))
        k = c / scale[:, None, :] / scale[:, :, None]
        w, x, y, z = k[:, 2:, :2].reshape(len(c), 4).T
        for rec in results(np.stack([w, x, y, z, w - x, z - y, w - x + z - y], axis=1), axes):
            out.append(dict(study="GSE282122", program=label, people=len(cov), sites=len(h), **rec))
    v = write("within", out, ["program"])
    print(v[v.program == "Adhesion"].round(4).to_string(index=False))


if __name__ == "__main__":
    chains()
    nested()
