from response import *


def main():
    cv = []
    for K in range(3, 10):
        b = np.load(T / f"K{K}.npy")
        tr, I = data()
        pop = xfer(b, tr)
        qt = pd.DataFrame(tr / 24.0, columns=dim).groupby(pop).mean()
        M = qt.Myeloid.idxmax()
        TC = qt["T"].idxmax()
        result = dict(
            rank=K,
            myeloid=qt.Myeloid.max(),
            T=qt["T"].max(),
            distinct=int(M != TC),
            SSE=((np.sqrt(tr / 24.0) - b[pop]) ** 2).sum(1).mean(),
        )
        cv.append(result)
    save(pd.DataFrame(cv), "Niche_ranks")
    stable = []
    for left in range(9):
        sel = I != left
        M, _, _ = kmeans(tr[sel], 7, n=10)
        ix = xfer(M, tr[~sel])
        row, col = linear_sum_assignment(cdist(M, cent))
        h = col[ix]
        truth = xfer(cent, tr[~sel])
        for u, k in enumerate(NM):
            a, b = h == u, truth == u
            stable.append(
                dict(
                    niche=k,
                    omit=left,
                    ari=adjusted_rand_score(h, truth),
                    jaccard=((a & b).sum() / (a | b).sum() if (a | b).any() else np.nan),
                )
            )
    a = pd.DataFrame(stable)
    a.to_pickle(T / "folds.pkl")
    agg = (
        a.groupby("niche")
        .agg(
            n=("jaccard", "count"),
            mean=("jaccard", "mean"),
            low=("jaccard", "min"),
            high=("jaccard", "max"),
            ari=("ari", "mean"),
        )
        .reset_index()
    )
    save(agg, "Niche_loo")
    print(agg.round(3))


def across():
    a = pd.read_table(U / "Niche_continuous.tsv")
    b = pd.read_table(U / "Transfer_sites.tsv")
    b = b[b.zone.eq("First")]
    teams = []
    for key, targets in [
        ("Myeloid", ["C1Q", "S100", "CXCL", "IFN"]),
        ("Fibroblast", ["Homing", "Remodel", "IFN", "CXCL"]),
        ("Epithelial", ["CXCL", "IFN", "Remodel"]),
    ]:
        for name in targets:
            c = a[(a.anchor == key) & a.program.eq(name)].rename(columns={"organ": "src"})
            d = b[b.program.eq(name)]
            assert len(c) == 2 and len(d) == 5
            k = pd.concat([c, d], ignore_index=True)[["src", "n", "effect", "lo", "hi"]]
            k["program"] = name
            k["anchor"] = key
            teams.append(k)
    df = pd.concat(teams)
    save(df, "Crossplatform_sites")
    rows = []
    for (key, name), f in df.groupby(["anchor", "program"]):
        t = st.ttest_1samp(f.effect, 0)
        l, h = t.confidence_interval()
        rows.append(
            dict(
                anchor=key,
                program=name,
                sources=len(f),
                samples=int(f.n.sum()),
                effect=f.effect.mean(),
                lo=l,
                hi=h,
                p=t.pvalue,
            )
        )
    z = pd.DataFrame(rows)
    z["q"] = st.false_discovery_control(z.p)
    save(z, "Crossplatform_summary")
    print(z.sort_values("p").round(5).to_string(index=False))


if __name__ == "__main__":
    across()
    main()
