from base import *
from scipy import stats as st

parts = pd.read_pickle(C / "parts.pkl")
dat = pd.read_pickle(C / "all.pkl")
obs = rd(O / "Regional_coupling.tsv")


def project(t, a, b):
    x = t[["Input", "Output"]].values
    p = t[["Local"]].values
    if a:
        p = t[["Local", "Effector"]].values
    u = np.column_stack([np.ones(len(p)), p])
    y = x - u @ np.linalg.lstsq(u, x, rcond=None)[0]
    r = st.pearsonr(*y.T).statistic
    return r, y


f = []
scatter = {}
org = []
meta = []
for j, (k, (g, h)) in enumerate(parts.items()):
    n = obs.iloc[j * 14]
    lab = n.cohort
    for e in [False, True]:
        if k == "Lung":
            corr = [project(t, e, 0)[0] for _, t in g.groupby(dat[k][0].who)]
            z = np.arctanh(corr)
            r = np.tanh(z.mean())
            test = st.ttest_1samp(z, 0)
            p = test.pvalue
            lo, hi = np.tanh(test.confidence_interval())
        else:
            r, y = project(g, e, 0)
            df = len(y) - 3 - int(e)
            p = 2 * st.t.sf(abs(r) * np.sqrt(df / (1 - r * r)), df)
            lo, hi = np.tanh(np.arctanh(r) + np.array([-1, 1]) * 1.96 / np.sqrt(df - 1))
            if not e:
                scatter[lab] = st.zscore(y)
        f.append(
            dict(
                cohort=lab,
                study=n.study,
                n=n.n,
                adjust="Markers and output" if e else "Markers",
                r=r,
                lo=lo,
                hi=hi,
                p=p,
            )
        )
for typ, df in [("Regional", obs[obs.level == "Regional"].copy())]:
    df["signal"] = df.marker + " " + df.program
    for k, x in df[df.cohort != "LN 2"].groupby("signal"):
        u = x.assign(z=np.arctanh(x.r)).groupby("study").z.mean()
        t = st.ttest_1samp(u, 0)
        l, h = np.tanh(t.confidence_interval())
        meta.append(dict(signal=k, sources=len(u), r=np.tanh(u.mean()), lo=l, hi=h, p=t.pvalue))
for a, key in [(f, "Regional_adjusted"), (meta, "Regional_summary")]:
    t = pd.DataFrame(a)
    t["q"] = st.false_discovery_control(t.p)
    t.to_csv(O / (key + ".tsv"), sep="\t", index=False)
    print(t.round(3).to_string(index=False))
pd.to_pickle(scatter, C / "partial.pkl")
