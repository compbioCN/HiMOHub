from prep import *
from scipy import stats as st
import statsmodels.api as sm
from statsmodels.duration.hazard_regression import PHReg
from core26.vascular import panels, common

DSETS = pd.read_pickle(P / "clean.pkl")
sets = {
    "Defense": "S100A7 S100A8 S100A9 PI3 LCN2 SERPINB3 SERPINB4".split(),
    "Gland": panels["Gland"],
    "Keratin response": panels["Keratin response"],
    "Barrier": panels["Barrier"],
    "Type 2": "POSTN CLCA1 SERPINB2".split(),
    "Basal": "KRT5 KRT15 KRT19".split(),
    "Eosinophils": "CCL24 CCL26 CLC RNASE2".split(),
    "Myeloid activation": panels["Myeloid activation"],
    **{k: panels[k] for k in common},
}
terms = pd.read_table(W / "core26/public/Axis26_cross_weights.tsv")
load = (
    pd.read_table(W / "core26/public/Axis26_loadings.tsv")
    .query('excluded=="Full"')
    .pivot(index="score", columns="axis", values="weight")
)
members = []
results = []
snap = {}


def save(data, name):
    t = pd.DataFrame(data)
    if "p" in t:
        assert np.isfinite(t.p).all()
        t["q"] = t.groupby(["study", "contrast"]).p.transform(st.false_discovery_control)
    t.to_csv(O / ("Return27_" + name + ".tsv"), sep="\t", index=False, float_format="%.10g")
    return t


def scores(k, idx, calib=None):
    m, y = DSETS[k]
    y = y.loc[idx]
    if calib is None:
        calib = y.index

    def z(t):
        return (t - t.loc[calib].mean()) / t.loc[calib].std(ddof=0)

    x = z(y[y.columns[y.loc[calib].std(ddof=0) > 0.05]])
    r = {}
    for name, g in sets.items():
        ok = [j for j in g if j in x]
        enough = len(ok) >= max(2, len(g) / 2)
        members.append(
            dict(
                study="GSE" + k,
                feature=name,
                proposed=len(g),
                mapped=len(ok),
                retained=enough,
                genes="|".join(ok),
            )
        )
        if enough:
            r[name] = x[ok].mean(1)
    r = z(pd.DataFrame(r))
    if set(common) <= set(r):
        r = r.join(z(r[common] @ load))
    for org, d in terms.groupby("origin"):
        g = [
            d.loc[(d.direction == sign) & d.gene.isin(x), "gene"].to_list()
            for sign in ["Higher", "Lower"]
        ]
        yes = min(map(len, g)) >= 25
        for sign, gg in zip(["Higher", "Lower"], g):
            members.append(
                dict(
                    study="GSE" + k,
                    feature=org + " " + sign,
                    proposed=50,
                    mapped=len(gg),
                    retained=yes,
                    genes="|".join(gg),
                )
            )
        if yes:
            r[org + " transfer"] = z(x[g[0]].mean(1) - x[g[1]].mean(1))
    assert np.isfinite(r.values).all()
    return r


def add(k, label, name, n, m, a, l, h, p, unit="SD", events=None):
    results.append(
        dict(
            study="GSE" + k,
            contrast=label,
            feature=name,
            people=n,
            observations=m,
            events=events,
            unit=unit,
            beta=a,
            lo=l,
            hi=h,
            p=p,
        )
    )


def paired(k, label, d):
    assert d.index.is_unique and np.isfinite(d.values).all()
    snap[label] = d
    for j in d:
        t = st.ttest_1samp(d[j], 0)
        l, h = t.confidence_interval()
        add(k, label, j, len(d), len(d), d[j].mean(), l, h, t.pvalue)


def compare(k, label, d, event, cov=None, ids=None):
    assert d.index.equals(event.index)
    X = pd.DataFrame({"Event": event.astype(float)}, index=d.index)
    if cov is not None:
        X = X.join(cov.astype(float))
    assert np.isfinite(X.values).all()
    X = sm.add_constant(X)
    opts = (
        dict(cov_type="HC3")
        if ids is None
        else dict(cov_type="cluster", cov_kwds={"groups": ids.to_numpy()})
    )
    n = len(d) if ids is None else ids.nunique()
    snap[label] = (d, X)
    for j in d:
        res = sm.OLS(d[j], X).fit(**opts, use_t=True)
        l, h = res.conf_int().loc["Event"]
        add(
            k,
            label,
            j,
            n,
            len(d),
            res.params.Event,
            l,
            h,
            res.pvalues.Event,
            events=int(event.sum()),
        )


def mucosa():
    k = "278888"
    m = DSETS[k][0]
    e = m[m["disease state"] == "EoE"].copy()
    e["id"] = e.title.str.split().str[-1]
    e["state"] = e.title.str.lower().str.split().str[2]
    assert e.groupby("id").Sex.nunique().max() == 1
    s = scores(k, e.index)
    pairs = {t: s.loc[d.index].set_axis(d.id) for t, d in e.groupby("state")}
    for l, r in [("high", "low"), ("high", "remission"), ("low", "remission")]:
        paired(k, "Esophagus " + l + " vs " + r, (pairs[l] - pairs[r]).dropna())
    k = "119136"
    m = DSETS[k][0]
    m = m[m.disease == "GPA"]
    s = scores(k, m.index)
    for t in ["Inactive", "Active"]:
        d = m[m.iloc[:, 2].isin(["Never", t])]
        compare(k, "Nasal " + t + " vs never", s.loc[d.index], d.iloc[:, 2].eq(t))
    k = "169360"
    m = DSETS[k][0]
    m = m[m["remission status"].isin(["Relapsed", "Non-relapsed"])]
    s = scores(k, m.index)
    event = m["remission status"].eq("Relapsed").astype(int)
    time = m["remission duration"].astype(float)
    for j in s:
        r = PHReg(time, s[[j]], status=event, ties="efron").fit(disp=False)
        l, h = np.exp(r.conf_int()[0])
        add(
            k,
            "After UC remission",
            j,
            len(m),
            len(m),
            np.exp(r.params[0]),
            l,
            h,
            r.pvalues[0],
            "HR",
            int(event.sum()),
        )


def airway():
    k = "115770"
    m = DSETS[k][0]
    m = m[(m["analysis.visit"] == "Visit 1a") & (m["used in analaysis"] == "Yes")]
    event = m["case.or.control.status.original"] == "Case"
    assert (
        len(m) == 101
        and event.sum() == 29
        and (m.loc[event, "csteroid.start.relative.to.visit"] == "After").all()
    )
    s = scores(k, m.index)
    compare(k, "First cold", s, event)
    k = "192861"
    a = DSETS[k][0]
    b = DSETS["292059"][0]
    d = a[(a.visit == "Randomization") & (a.treatment != "NA")]
    assert len(d) == 279
    s = scores(k, d.index)
    ex = d["exacerbation number"].astype(int)
    t = d["time in study in years"].astype(float)
    tr = d.treatment.eq("Mepolizumab").astype(int)
    print("Total exacerbations", ex.sum(), t.min(), t.sum())
    for j in s:
        X = sm.add_constant(pd.concat([tr, s[j]], axis=1))
        m = sm.GLM(ex, X, family=sm.families.Poisson(), offset=np.log(t)).fit(cov_type="HC0")
        l, h = np.exp(m.conf_int().loc[j])
        add(
            k,
            "At randomization",
            j,
            len(ex),
            len(ex),
            np.exp(m.params[j]),
            l,
            h,
            m.pvalues[j],
            "IRR",
            int(ex.sum()),
        )
    c = a.join(b, how="inner", lsuffix="1", rsuffix="2")
    assert len(c) == 603 and (c.treatment1 == c.treatment2).all()
    assert c.groupby(["donorid", "visit1"]).size().max() == 1
    assert c.groupby("donorid")["exacerbation number"].nunique().max() == 1
    k = "292059"
    d = b[b.illness.isin(["Cold", "Exacerbation"])].copy()
    assert len(d) == 176 and d.donorid.nunique() == 108
    e = c[(c.visit1 == "Visit 3") & (c.illness == "NA")]
    # Score reference independent of outcome. Restrict visit 3 to no labelled illness.
    s = scores(k, e.index.union(d.index), e.index)
    tr = d.treatment.eq("Mepolizumab").astype(int)
    ev = d.illness.eq("Exacerbation")
    compare(k, "During illness", s.loc[d.index], ev, tr, d.donorid)
    for name, q in [("Placebo", False), ("Mepolizumab", True)]:
        ix = d[tr.eq(q)].index
        compare(k, "During illness on " + name, s.loc[ix], ev.loc[ix], ids=d.loc[ix].donorid)
    y = s.loc[d.index].groupby([d.donorid, d.illness]).mean()
    p = (y.xs("Exacerbation", level=1) - y.xs("Cold", level=1)).dropna()
    assert len(p) == 18
    paired(k, "Within child", p)
    # Only numbered later visits, earliest recorded event, never classify unknown events by accession order.
    later = d[
        d.visit.str.startswith("visit") & (d.visit > "visit03") & d.donorid.isin(e.donorid)
    ].sort_values("visit")
    assert len(later) == 49 and later.groupby(["donorid", "visit"]).size().max() == 1
    z = later.drop_duplicates("donorid")
    first = s.loc[z.index].set_axis(z.donorid)
    orig = s.loc[e.index].set_axis(e.donorid).loc[z.donorid]
    group = z.set_index("donorid").illness.eq("Exacerbation")
    arm = z.set_index("donorid").treatment.eq("Mepolizumab")
    assert len(group) == 38 and group.sum() == 11
    compare(k, "Before later illness", orig, group, arm)
    compare(k, "Change to later illness", first - orig, group, arm)


if __name__ == "__main__":
    mucosa()
    airway()
    t = save(results, "effects")
    save(members, "membership")
    pd.to_pickle(snap, P / "snap.pkl")
    print(t[t.q < 0.06].round(4).to_string(index=False))
    print(
        t[t.contrast.isin(["Before later illness", "After UC remission", "At randomization"])]
        .sort_values("p")
        .groupby("contrast")
        .head(3)
        .round(4)
        .to_string(index=False)
    )
