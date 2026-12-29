from base import *
from scipy import stats as st

obs = rd(O / "Regional_coupling.tsv")
f = rd(O / "Regional_adjusted.tsv")
out = []
for key in ("Markers", "Markers and output"):
    a = f[(f.adjust == key) & f.cohort.ne("LN 2")].copy()
    # Report both the correlation over sources and its dependence on the skin and CD groups.
    for scope, keep in [
        ("All", a),
        ("Outside gut and skin", a[~a.cohort.str.contains("Gut|PsO|AD")]),
        ("Exclude small studies", a[a.n >= 20]),
    ]:
        t = keep.assign(z=np.arctanh(keep.r)).groupby("study").z.mean()
        e = st.ttest_1samp(t, 0)
        lo, hi = np.tanh(e.confidence_interval())
        out.append(
            dict(
                adjustment=key,
                scope=scope,
                n=keep.n.sum(),
                studies=len(t),
                r=np.tanh(t.mean()),
                lo=lo,
                hi=hi,
                p=e.pvalue,
            )
        )
w = pd.DataFrame(out)
w["q"] = st.false_discovery_control(w.p)
print(w.round(5).to_string(index=False))
w.to_csv(O / "Adjusted_summary.tsv", sep="\t", index=False)
