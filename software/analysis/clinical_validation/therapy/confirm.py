from paired import *


def compare():
    frame = pd.read_pickle("trials.pkl")
    rows = []
    raw = pd.read_pickle("private.pkl")
    b0, l0, b, l = raw["PsO", 12]
    for key in ["Four", "Early", "S100", "Effector"]:

        def delta(a, b):
            return (b[key] - a[key]) - (b.M - a.M)

        d, c = [delta(*frame[k]) for k in ["A1073", "A1074"]]
        x = delta(l0, l)
        q = st.ttest_ind(d, c, equal_var=False)
        lo, hi = q.confidence_interval()
        rows.append(
            dict(
                panel=key,
                cohort="GSE201827",
                n=len(d) + len(c),
                mean=d.mean() - c.mean(),
                lo=lo,
                hi=hi,
                p=q.pvalue,
            )
        )
        rows.append(dict(panel=key, cohort="E-MTAB-14509", **one(x)))
    print(save(rows, "myeloid_gap", True).round(5).to_string(index=False))
    # Rank-based comparisons with reference pooled over visits to avoid rank saturation when S100A9 is abundant at baseline.
    rank = pd.read_pickle(D16 / "paired/inputs.pkl")
    rank2 = []
    for j in [0, 1]:
        a = pd.concat([rank["14509", str(w)][j] for w in [0, 1, 12]], keys=[0, 1, 12])
        y = align(a, a)
        m = read(P / "genes.tsv").query('cohort=="PsO"').set_index("panel")
        m = m.loc[["Four", "S100", "Early", "S100clean"]]
        r = pd.DataFrame({k: y[l.genes.split("|")].mean(1) for k, l in m.iterrows()})
        rank2.append(align(r, r))
    arr = []
    for k in ["Four", "S100", "Early", "S100clean"]:
        B, L = [z.loc[12, k] - z.loc[0, k] for z in rank2]
        t = one(L - B)
        arr.append(dict(panel=k, r=B.corr(L), **t))
    print(save(arr, "rank_check", True))


if __name__ == "__main__":
    compare()
