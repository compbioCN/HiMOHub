from discovery import *
from scipy import stats as st
from scipy.optimize import linear_sum_assignment

NM = ["Myeloid", "Mixed epithelium", "Other", "Epithelium", "Stroma", "Epithelial core", "T cell"]
short = ["Myeloid", "Mixed", "Other", "Epi", "Stroma", "Core", "T cell"]
programs = [*P, "IFN minus S100", "CXCL minus S100", "C1Q minus S100"]
cent = np.load(T / "K7.npy")
dim = ["Other", "Myeloid", "T", "Epithelial", "Fibroblast"]
queries = [
    [
        "S100",
        "C1Q",
        "CXCL",
        "Inflammatory",
        "IFN",
        "IFN minus S100",
        "CXCL minus S100",
        "C1Q minus S100",
    ],
    ["Cytotoxic", "Tsignal", "IFN"],
    ["Early", "IFN", "CXCL", "Remodel", "Cycle"],
    ["Early", "IFN", "CXCL", "ECM", "Homing", "Remodel", "Contract"],
]


def classify():
    out = []
    centers = []
    shifts = []
    examples = []
    samples = []
    np.seterr(divide="raise", invalid="raise")
    for j, o in enumerate(cells()):
        c = o["c"]
        field = o["field"]
        B = o["B"]
        unit = o["unit"].item()
        organ = o["organ"].item()
        dx = o["dx"].item()
        case = dx not in ["HC", "Ctrl"]
        info = dict(unit=unit, organ=organ, dx=dx, case=case)
        dist = cdist(np.sqrt(B / 24.0), cent)
        pred = dist.argmin(1)
        np.save(T / f"predict{j}.npy", pred.astype("i1"))
        samples.append(dict(**info, total=len(pred), average=dist.min(1).mean()))
        for i, kk in enumerate(NM):
            ii = pred == i
            n = ii.sum()
            out.append(
                dict(
                    **info,
                    niche=kk,
                    n=n,
                    pct=100 * n / len(c),
                    distance=dist[ii, i].mean() if n else np.nan,
                )
            )
            if n >= 20:
                centers.append(dict(**info, niche=kk, n=n, **dict(zip(dim, B[ii].mean(0) / 24))))
        r = o["adj"]
        a, b, d, e = (
            list(P).index("IFN"),
            list(P).index("S100"),
            list(P).index("CXCL"),
            list(P).index("C1Q"),
        )
        r = np.c_[r, r[:, a] - r[:, b], r[:, d] - r[:, b], r[:, e] - r[:, b]]
        for h in np.unique(field):
            jj = field == h
            samples0 = np.bincount(pred[jj], minlength=7)
            examples.append(
                dict(
                    **info,
                    j=j,
                    fid=h,
                    focus=min(samples0[0], samples0[-1], samples0[4]),
                    total=len(pred[jj]),
                )
            )
        for v in range(4):
            for w, left, right in [
                ("T vs myeloid", 6, 0),
                ("T vs stroma", 6, 4),
                ("Myeloid vs stroma", 0, 4),
            ]:
                ix = np.flatnonzero((c == v) & np.isin(pred, [left, right]))
                if len(ix) < 30:
                    continue
                B0 = pd.factorize(pd.MultiIndex.from_arrays([field[ix], o["subtype"][ix]]))[0]
                yes = pred[ix] == left
                na = np.bincount(B0, yes)
                nb = np.bincount(B0, ~yes)
                wt = np.where(yes, nb[B0], -na[B0]) / (na + nb)[B0]
                if min((wt < 0).sum(), (wt > 0).sum()) < 15:
                    continue
                wt /= wt[wt > 0].sum()
                mean = wt @ r[ix]
                for gene in queries[v]:
                    gi = programs.index(gene)
                    if np.isfinite(mean[gi]) and r[ix, gi].std() > 1e-7:
                        shifts.append(
                            dict(
                                **info,
                                anchor=L[v],
                                contrast=w,
                                program=gene,
                                delta=mean[gi],
                                first=(wt > 0).sum(),
                                second=(wt < 0).sum(),
                            )
                        )
        print(j, organ, len(pred), flush=True)
    for key, rows in [
        ("scopes", samples),
        ("shares", out),
        ("composition", centers),
        ("responses", shifts),
        ("maps", examples),
    ]:
        pd.DataFrame(rows).to_pickle(T / (key + ".pkl"))
    save(pd.DataFrame(cent, columns=dim).assign(niche=NM), "Niche_centroids")


def read(k):
    return pd.read_pickle(T / (k + ".pkl"))


def contrast(X, keys, group, x, tag, Y=None):
    rows = []
    for cond, t in X.groupby(keys):
        v = t[x].dropna()
        n = len(v)
        if n < 3 or v.std() == 0:
            continue
        c0 = 0
        change = v.mean()
        res = st.ttest_1samp(v, 0)
        if Y is not None:
            z = Y.loc[np.logical_and.reduce([Y[k].eq(a) for k, a in zip(keys, cond)]), x].dropna()
            c0 = len(z)
            if c0 < 3:
                continue
            change -= z.mean()
            res = st.ttest_ind(v, z, equal_var=False)
        lo, hi = res.confidence_interval()
        rows.append(
            dict(
                **dict(zip(keys, cond)),
                n=n,
                reference=c0,
                effect=change,
                lo=lo,
                hi=hi,
                p=res.pvalue,
            )
        )
    q = pd.DataFrame(rows)
    q["q"] = st.false_discovery_control(q.p)
    save(q, tag)
    return q


def go():
    s = read("shares")
    a = read("responses")
    b = read("composition")
    v = read("scopes")
    save(
        v.groupby(["organ", "dx"])
        .agg(units=("unit", "nunique"), cells=("total", "sum"), distance=("average", "mean"))
        .reset_index(),
        "Niche_scope",
    )
    save(b.groupby(["organ", "niche"])[dim].mean().reset_index(), "Niche_composition")
    save(
        s.groupby(["organ", "dx", "niche"])
        .agg(n=("pct", "size"), count=("n", "sum"), percent=("pct", "mean"), sd=("pct", "std"))
        .reset_index(),
        "Niche_fractions",
    )
    print(b.groupby(["organ", "niche"])[dim].mean().round(3))
    h = contrast(s[s.case], ["organ", "niche"], None, "pct", "Niche_case_shifts", s[~s.case])
    print("Case", h.round(4).to_string(index=False))
    keys = ["organ", "anchor", "contrast", "program"]
    h = contrast(a[a.case], keys, None, "delta", "Niche_response")
    j = h.set_index(keys)
    z = j.loc["Colon"].join(j.loc["Kidney"], how="inner", lsuffix="_colon", rsuffix="_kidney")
    z["p"] = np.where(z.effect_colon * z.effect_kidney > 0, np.maximum(z.p_colon, z.p_kidney), 1)
    z["q"] = st.false_discovery_control(z.p)
    save(z.reset_index(), "Niche_shared")
    print(
        "Shared", z.sort_values("p")[["effect_colon", "effect_kidney", "p", "q"]].head(16).round(5)
    )
    print(h[h.contrast == "T vs myeloid"].round(5).to_string(index=False))
    k = contrast(a[a.case], keys, None, "delta", "Niche_disease_modulation", a[~a.case])
    print("Dx", k.sort_values("p").head(7).round(5).to_string(index=False))


if __name__ == "__main__":
    classify()
    go()
