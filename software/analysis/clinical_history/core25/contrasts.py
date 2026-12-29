from paired import *


def run():
    arms, info, allv = pd.read_pickle(Q / "paired.pkl")
    test = []
    cov = []
    summary0 = []
    genes = []
    cols = [
        "Complement",
        "Collagen",
        "Collagen minus C1q",
        "Junctions minus C1q",
        "Collagen minus Myeloid",
    ]
    for (k, arm), (x, y, u, g) in arms.items():
        u = u.copy()
        u[cols[2]] = u.Collagen - u.Complement
        u[cols[3]] = u.Junctions - u.Complement
        u[cols[4]] = u.Collagen - u.Myeloid
        for col in cols:
            test.append(
                dict(
                    **tag(k),
                    arm=arm,
                    measure=col,
                    people=len(u),
                    higher=(u[col] > 0).sum(),
                    **summary(u[col]),
                )
            )
        if arm == "Active":
            for a, b in [
                ("Collagen", "Complement"),
                ("Collagen minus C1q", "Vascular vs adhesion"),
                ("Collagen minus C1q", "Adhesion"),
                ("Collagen minus C1q", "Junctions"),
                ("Complement", "Adhesion"),
                ("Collagen", "Adhesion"),
            ]:
                cov.append(
                    dict(**tag(k), pairing=a + " vs " + b, people=len(u), **corr(u[a], u[b]))
                )
    for (k, arm), (x, y, u, g) in arms.items():
        if arm != "Placebo":
            continue
        for col in cols:

            def sig(j):
                a = arms[k, j][2]
                if col in a:
                    return a[col]
                u, v = col.split(" minus ")
                return a[u] - a["Complement" if v == "C1q" else v]

            t = sig("Active")
            f = sig(arm)
            r = st.ttest_ind(t, f, equal_var=False)
            test.append(
                dict(
                    **tag(k),
                    arm="Between arms",
                    measure=col,
                    people=len(t) + len(f),
                    higher=None,
                    beta=t.mean() - f.mean(),
                    lo=r.confidence_interval().low,
                    hi=r.confidence_interval().high,
                    p=r.pvalue,
                )
            )
    s = save(test, "matrix", "arm")
    g = save(cov, "matrix_links")
    for (arm, m), y in s.groupby(["arm", "measure"]):
        for tissue, k in [("All", y), *y.groupby("tissue")]:
            if len(k) < 3:
                continue
            summary0.append(
                dict(
                    arm=arm,
                    measure=m,
                    tissue=tissue,
                    people=k.people.sum(),
                    studies=len(k),
                    positive=(k.beta > 0).sum(),
                    **summary(k.beta),
                )
            )
    for a, y in g.groupby("pairing"):
        summary0.append(
            dict(
                arm="Correlation",
                measure=a,
                tissue="All",
                people=y.people.sum(),
                studies=len(y),
                positive=(y.beta > 0).sum(),
                **fisher(y.beta),
            )
        )
    z = save(summary0, "matrix_summary", "arm")
    print(
        z.query('arm=="Active" or (arm=="Between arms" and tissue=="All") or arm=="Correlation"')
        .round(3)
        .to_string(index=False)
    )


if __name__ == "__main__":
    run()
