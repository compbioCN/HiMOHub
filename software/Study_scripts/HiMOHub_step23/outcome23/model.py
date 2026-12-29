"""Does an activity contrast transfer to time to relapse? Separate analyses in UC and RA."""

import json
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats as st
from statsmodels.duration.hazard_regression import PHReg

D = Path(__file__).resolve().parent
Q = D / "private"
O = D / "public"
coh = pd.read_pickle(D.parent / "core23/private/study.pkl")
uc = {
    "CXCR6/ZNF683": "CXCR6 ZNF683",
    "IL23R/CCL20": "IL23R CCL20",
    "GZMA/GNLY": "GZMA GNLY",
    "Interferon": "IFI44L ISG15 STAT1",
    "CXCL9/10": "CXCL9 CXCL10",
    "CD247/CD2": "CD247 CD2",
    "Myeloid stress": "S100A8 S100A9 S100A12 IL1B VCAN",
    "C1Q": "C1QA C1QB C1QC",
    "CXCL1/8": "CXCL1 CXCL8",
    "JCHAIN/SDC1": "JCHAIN SDC1",
    "REG1A/B": "REG1A REG1B",
}
ra = {
    "Retention genes": "ITGAE CD69 CXCR6 ZNF683 ITGA1",
    "Type 17 subset": "IL23R CCL20 IL22",
    "Effector": "GZMA GZMB GZMH PRF1 GNLY CCL5",
    "Interferon": "IFI44L OAS1 OAS3 IFIT1 IFIT3 ISG15 MX1 STAT1",
}


def z(x):
    return (x - x.mean()) / x.std(ddof=0)


def read(k):
    x, m = coh[k]
    assert x.index.equals(m.index)
    a = pd.DataFrame(
        [
            dict(u.split(": ", 1) for u in json.loads(l) if ": " in u)
            for l in m.characteristics_json
        ],
        index=m.index,
    )
    a["title"] = m.title
    return x, a


def score(x, sets):
    y = pd.DataFrame({k: z(x[g.split()]).mean(axis=1, skipna=False) for k, g in sets.items()})
    y = z(y)
    assert np.isfinite(y.values).all()
    return y


def export(t, n, by=None):
    t = pd.DataFrame(t)
    if "p" in t:
        assert np.isfinite(t.p).all()
        t["q"] = (
            t.groupby(by).p.transform(st.false_discovery_control)
            if by
            else st.false_discovery_control(t.p)
        )
    t.to_csv(O / f"Outcome23_{n}.tsv", sep="\t", float_format="%.10g", index=False)
    return t


def activity(k):
    x, a = read(k)
    if k == "53306":
        i = a.patient.str.extract("#([0-9]+)", expand=False)
        b = a["disease state"].eq("ulcerative colitis active")
    elif k == "179285":
        i = (
            a.title.str.split("_")
            .str[0]
            .where(a.diagnosis.eq("Ulcerative colitis") & a.title.str.contains("sigmoid"))
        )
        x = np.log2(1 + x)
        b = a.inflammation.eq("Inflamed")
    else:
        u = a[a.disease == "ulcerative colitis"]
        assert len(u) == 97 and u.title.is_unique
        y = score(x.loc[u.index], uc)
        return y[u["disease activity"] == "active"], y[u["disease activity"] == "inactive"]
    x = x.groupby([i, b]).mean()
    ids = x.xs(True, level=1).index.intersection(x.xs(False, level=1).index)
    if k == "179285":
        print("Between batch pairs:", (a.batch.groupby(i).nunique().loc[ids] > 1).sum())
    y = score(x.loc[ids], uc)
    return y.xs(True, level=1).loc[ids], y.xs(False, level=1).loc[ids]


def transfer(t):
    w = t.mean(axis=0)
    return w / w.sum()


act = {k: activity(k) for k in ["53306", "59071", "179285"]}
effects = pd.DataFrame({k: x.mean() - y.mean() for k, (x, y) in act.items()}).T


def project(x, w):
    y = x.copy()
    y["Activity index"] = z(x @ w)
    return y


out = []
for k, (x, y) in act.items():
    w = transfer(effects.drop(k))
    s = project(pd.concat([x, y], ignore_index=True), w)
    for j in s:
        u, v = s[j].iloc[: len(x)], s[j].iloc[len(x) :]
        paired = k != "59071"
        test = st.ttest_rel(u, v) if paired else st.ttest_ind(u, v, equal_var=False)
        l, h = test.confidence_interval()
        out.append(
            dict(
                series="GSE" + k,
                signal=j,
                paired=paired,
                active=len(u),
                reference=len(v),
                people=len(u) if paired else len(u) + len(v),
                beta=u.mean() - v.mean(),
                lo=l,
                hi=h,
                p=test.pvalue,
            )
        )
print(export(out, "activity").to_string(index=False))
pd.to_pickle(act, Q / "states.pkl")
w = transfer(effects)
export(
    [
        dict(
            disease=dis,
            signal=j,
            genes=g,
            features=len(g.split()),
            weight=w.get(j, 0.0) if dis == "UC" else 0.0,
        )
        for dis, G in [("UC", uc), ("RA", ra)]
        for j, g in G.items()
    ],
    "genes",
)
for k in ["169360", "122612"]:
    x, a = read(k)
    if k == "169360":
        a = a[a["remission status"].isin(["Relapsed", "Non-relapsed"])]
        event = a["remission status"].eq("Relapsed")
        time = a["remission duration"].astype(float)
        s = project(score(x.loc[a.index], uc), w)
        strata = {"Unstratified": None}
        assert len(a) == 19 and event.sum() == 9
    else:
        event = a["flare event"].eq("flare")
        time = a["censor time (days)"].astype(float)
        s = score(x, ra)
        strata = {
            "Sequencing": a["sequencing batch"].to_numpy(),
            "Extraction": a["extraction batch"].to_numpy(),
            "Unstratified": None,
        }
        assert len(a) == 44 and event.sum() == 23
    assert a.title.is_unique and s.index.equals(time.index) and time.min() > 0
    s["Retention gap"] = z(s.iloc[:, 0] - s.iloc[:, 1])
    s.assign(time=time, event=event).to_pickle(Q / f"index_{k}.pkl")
    print(k, time.groupby(event).describe())
    out = []
    for mod, batch in strata.items():
        for j in s:
            fit = PHReg(
                time.to_numpy(),
                s[[j]].to_numpy(),
                status=event.to_numpy().astype(int),
                strata=batch,
                ties="efron",
            ).fit(disp=0)
            l, h = np.exp(fit.conf_int()[0])
            out.append(
                dict(
                    series="GSE" + k,
                    signal=j,
                    strata=mod,
                    people=len(s),
                    events=int(event.sum()),
                    hr=np.exp(fit.params[0]),
                    lo=l,
                    hi=h,
                    p=fit.pvalues[0],
                )
            )
    print(export(out, "relapse" if k == "169360" else "flare", "strata").to_string(index=False))
