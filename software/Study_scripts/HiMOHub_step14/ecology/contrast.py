"""Compartment contrast with common diagnosis support."""

from bulk import *


def model(t):
    n = len(t)
    Z = np.arctanh(np.clip(t.r, -0.999, 0.999))
    X = np.column_stack(
        [
            np.ones(n),
            t.local,
            pd.get_dummies(t.dx, drop_first=True),
            pd.get_dummies(t.assay, drop_first=True),
        ]
    ).astype(float)
    R = np.linalg.pinv(X)
    coef = R @ Z
    w = R[1] * (Z - X @ coef) / (1 - (X * R.T).sum(1)).clip(1e-6)
    se = np.linalg.norm(w)
    df = n - np.linalg.matrix_rank(X)
    b = coef[1]
    p = 2 * st.t.sf(abs(b) / se, df)
    return dict(dz=b, lo=b - se * st.t.ppf(0.975, df), hi=b + se * st.t.ppf(0.975, df), p=p)


def main():
    q = read("bulk_units.tsv")
    q["local"] = ~q.tissue.isin(["Blood", "PBMC", "Leukocytes"])
    diag = dict(zip(tr.plans.disease_id, tr.plans.disease))
    print(q.unit.value_counts())
    out = []
    dd = []
    for (group, adj, partner), t in q.groupby(["group", "adj", "partner"]):
        t = t[t.groupby("dx").local.transform("nunique") == 2].copy()
        if t.dx.nunique() < 4:
            continue
        t["z"] = np.arctanh(t.r.clip(-0.999, 0.999))
        a = t.groupby("dx").apply(
            lambda v: v.loc[v.local, "z"].mean() - v.loc[~v.local, "z"].mean(), include_groups=False
        )
        item = dict(group=group, adj=adj, partner=partner)
        for k, u in t.groupby("dx"):
            dd.append(
                dict(
                    **item,
                    dx=k,
                    disease=diag[k],
                    tissues=u.local.sum(),
                    blood=(~u.local).sum(),
                    r_local=np.tanh(u.loc[u.local, "z"].mean()),
                    r_blood=np.tanh(u.loc[~u.local, "z"].mean()),
                )
            )
        out.append(
            dict(
                **item,
                dx=len(a),
                n=len(t),
                local=t.local.sum(),
                positive=(a > 0).sum(),
                **model(t),
                paired=a.mean(),
                p_paired=st.ttest_1samp(a, 0).pvalue,
            )
        )
    f = bh(bh(pd.DataFrame(out), "p_paired", "q_paired"))
    save(f, "compartment_test")
    y = pd.DataFrame(dd)
    save(y, "compartment_dx")
    print(f.query('group=="case" and partner=="Early"').to_string(index=False))
    print(y.query('group=="case" and partner=="Early" and adj=="Basic"').to_string(index=False))
    # Differential coupling by case vs control, restricted to matching project and tissue.
    ref = q.query('group=="ref"')
    d = q.query('group=="case"').merge(
        ref,
        on=["project", "idx", "block", "adj", "partner", "tissue", "dx", "local"],
        suffixes=["_case", "_ref"],
    )
    d["z"] = np.arctanh(d.r_case.clip(-0.999, 0.999)) - np.arctanh(d.r_ref.clip(-0.999, 0.999))
    save(d, "case_ref_source")
    rows = []
    for (k, p, ll), u in d.groupby(["adj", "partner", "local"]):
        if len(u) < 5:
            continue
        e = u.z.mean()
        f = st.ttest_1samp(u.z, 0)
        lo, hi = f.confidence_interval()
        rows.append(
            dict(
                region="Tissues" if ll else "Blood",
                adj=k,
                partner=p,
                n=len(u),
                dz=e,
                lo=lo,
                hi=hi,
                p=f.pvalue,
            )
        )
    res = bh(pd.DataFrame(rows))
    save(res, "case_ref_test")
    print(res.query('partner=="Early"'))


if __name__ == "__main__":
    main()
