from branch import *
import sys

sys.path.append(str(home / "program_catalog/discovery"))
import transfer as tr

markers = {
    "M": "CSF1R AIF1 C1QC FCER1G LST1 MS4A7 TYROBP",
    "Epi": "EPCAM KRT8 KRT19 KRT5 KRT14 KRT18",
    "Endo": "CDH5 CD34 KDR PECAM1 VWF",
    "Fib": "COL1A1 COL1A2 DCN DPT LUM",
    "T": "CD3D TRAC CD2 CD3E",
    "B": "CD19 MS4A1 CD79A CD79B",
}
rg = {k: tuple(v.split()) for k, v in markers.items()}
tr.genes = sorted(set(tr.genes).union(*rg.values()))


def pull(s):
    if s.covariates == "pair":
        return []
    X, a = tr.design(s)
    values = {}
    for k, li in {**arms, **rg}.items():
        j = a.columns.intersection(li)
        if len(j) >= 0.8 * len(li) if k in arms else len(j) >= 2:
            values[k] = a[j].mean(axis=1).values
    if "Vascular" not in values or "Early" not in values:
        return []
    rows = []
    for ga, h in [("case", 1), ("ref", 0)]:
        take = X[:, 1] == h
        n = sum(take)
        K = np.delete(X[take], 1, axis=1)
        if n < 10:
            continue
        for adj, cols in [
            ("Basic", []),
            ("Stress and IFN", ["Stress", "IFN"]),
            ("Cell markers", ["Stress", "IFN"] + list(rg)),
        ]:
            if not all(g in values for g in cols):
                continue
            L = np.column_stack([K] + [rankdata(values[k][take]) for k in cols])
            if n - np.linalg.matrix_rank(L) - 1 < 5:
                continue
            for key in ("Early", "Cytokine", "Early TF"):
                if key not in values:
                    continue
                r, df = regression(values["Vascular"][take], values[key][take], L)
                rows.append(
                    dict(
                        project=s.project,
                        idx=s.idx,
                        block=s.block,
                        assay=s.assay,
                        dx=s.disease_id,
                        tissue=s.compartment,
                        unit=s.unit,
                        group=ga,
                        n=n,
                        adj=adj,
                        partner=key,
                        r=r,
                        df=df,
                    )
                )
    return rows


def main():
    from multiprocessing import get_context

    with get_context("fork").Pool(6) as p:
        ll = p.map(pull, [s for _, s in tr.plans.iterrows()])
    d = pd.DataFrame(sum(ll, []))
    q = d.sort_values(["n", "df", "idx"], ascending=[False, False, True]).drop_duplicates(
        ["group", "adj", "partner", "block"]
    )
    save(q, "bulk_units")
    q["region"] = q.tissue.where(~q.tissue.isin(["PBMC", "Blood", "Leukocytes"]), "Blood and PBMC")
    # Selected tissue estimates have one contrast per source.
    print(q.tissue.value_counts().to_dict())
    out = []
    for region, frame in [
        ("All", q),
        ("Tissues", q[q.region != "Blood and PBMC"]),
        ("Blood", q[q.region == "Blood and PBMC"]),
    ] + list(q[q.region != "Blood and PBMC"].groupby("region")):
        for (gp, adj, k), t in frame.groupby(["group", "adj", "partner"]):
            if len(t) < 5:
                continue
            val = meta(t.r.values, t.df.values)
            out.append(
                dict(
                    region=region,
                    group=gp,
                    adj=adj,
                    partner=k,
                    sources=len(t),
                    n=t.n.sum(),
                    diagnoses=t.dx.nunique(),
                    r=val[0],
                    lo=val[1],
                    hi=val[2],
                    p=val[3],
                )
            )
    f = bh(pd.DataFrame(out))
    save(f, "bulk_tests")
    print(f.query("group=='case' and partner=='Early'").to_string(index=False))


if __name__ == "__main__":
    main()
