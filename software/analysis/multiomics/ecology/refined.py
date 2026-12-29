from bulk import *
from contrast import model


def collect(s):
    X, a = tr.design(s)
    val = {}
    for k, li in {**arms, **rg}.items():
        j = a.columns.intersection(li)
        frac = 0.8 if k in ["Vascular", "Early"] else 0.5 if k in arms else 0.3
        if len(j) >= frac * len(li):
            val[k] = a[j].mean(1).values
    if "Vascular" not in val or "Early" not in val:
        return []
    rows = []
    cond = X[:, 1] == 1
    n = int(cond.sum())
    K = np.delete(X[cond], 1, axis=1)
    for mode, cols in [
        ("Basic", []),
        ("Stress and IFN", ["Stress", "IFN"]),
        ("Marker adjusted", ["Stress", "IFN"] + list(rg)),
        ("Composition proxies", list(rg)),
    ]:
        if not all(g in val for g in cols):
            continue
        L = np.column_stack([K] + [rankdata(val[k][cond]) for k in cols])
        if n - np.linalg.matrix_rank(L) - 1 < 5:
            continue
        r, df = regression(val["Vascular"][cond], val["Early"][cond], L)
        rows.append(
            dict(
                project=s.project,
                idx=s.idx,
                block=s.block,
                assay=s.assay,
                dx=s.disease_id,
                tissue=s.compartment,
                unit=s.unit,
                n=n,
                adj=mode,
                r=r,
                df=df,
            )
        )
    return rows


def main():
    from multiprocessing import get_context

    ids = read("bulk_units.tsv").query('group=="case" and adj=="Basic" and partner=="Early"').idx
    with get_context("fork").Pool(6) as p:
        ll = p.map(collect, [s for _, s in tr.plans[tr.plans.idx.isin(ids)].iterrows()])
    d = pd.DataFrame(sum(ll, []))
    d["local"] = ~d.tissue.isin(["Blood", "Leukocytes", "PBMC"])
    assert d.block.nunique() == 120
    save(d, "refined_source")
    out = []
    for mode, g in d.groupby("adj"):
        t = g[g.groupby("dx").local.transform("nunique") == 2].copy()
        t["z"] = np.arctanh(t.r.clip(-0.999, 0.999))
        a = t.groupby("dx").apply(
            lambda v: v.loc[v.local, "z"].mean() - v.loc[~v.local, "z"].mean(), include_groups=False
        )
        out.append(dict(adj=mode, dx=t.dx.nunique(), m=len(t), positive=sum(a > 0), **model(t)))
    f = bh(pd.DataFrame(out))
    save(f, "refined_contrasts")
    print(f.to_string(index=False))


if __name__ == "__main__":
    main()
