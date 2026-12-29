from pathlib import Path
import pandas as pd, numpy as np, scipy.stats as st
from itertools import combinations

D = Path(__file__).resolve().parent
V = D.parents[1] / "HiMOHub_step21"
P = D / "public"
Q = D / "private"
SK = V / "resolution"
studies = pd.read_pickle(Q / "scores.pkl")
scores = pd.read_pickle(SK / "private/scores.pkl")
skin = pd.read_pickle(SK / "private/endpoints.pkl")
names = ["Myeloid", "IFN", "Cytotoxic", "Tcell", "Effector", "MNP", "OAS"]
CM = ["Cytotoxic minus Myeloid", "Cytotoxic minus IFN", "IFN minus Myeloid", "Effector minus Tcell"]
core = names[:3] + CM[:3]


def out(rows, name, by=None):
    t = pd.DataFrame(rows)
    if "p" in t:
        if by:
            t["q"] = t.groupby(by).p.transform(st.false_discovery_control)
        else:
            t["q"] = st.false_discovery_control(t.p)
    t.to_csv(P / ("Recovery_" + name + ".tsv"), sep="\t", index=False, float_format="%.10g")
    return t


def test(y):
    y = pd.Series(y).dropna()
    assert y.std() > 0
    r = st.ttest_1samp(y, 0)
    l, h = r.confidence_interval()
    return dict(n=len(y), beta=y.mean(), se=st.sem(y), lo=l, hi=h, p=r.pvalue)


def diff(y, x):
    r = st.ttest_ind(y, x, equal_var=False)
    l, h = r.confidence_interval()
    return dict(
        n=len(y) + len(x),
        beta=y.mean() - x.mean(),
        se=np.sqrt(st.sem(y) ** 2 + st.sem(x) ** 2),
        lo=l,
        hi=h,
        p=r.pvalue,
    )


def add(t):
    v = t.copy()
    for c in CM:
        k, b = c.split(" minus ")
        v[c] = v[k] - v[b]
    if "Stress" in t:
        v["Cytotoxic minus Stress"] = v.Cytotoxic - v.Stress
    return v


terms = names + ["Stress", "Ig", "Stromal", "Homing", "MMP"]


def pair(k, t, visit, arm="Active", ref=False, keepall=False):
    v = t[(t.arm == arm) & (t.ref == ref)].set_index(["who", "site", "visit"])
    a = v.xs(0, level="visit")
    b = v.xs(visit, level="visit")
    i = a.index.intersection(b.index)
    a, b = a.loc[i], b.loc[i]
    if "articulation" in a and not keepall:
        i = a.index[a.articulation == b.articulation]
        a, b = a.loc[i], b.loc[i]
    return a, b


def delta(a, b):
    m = [k for k in terms if k in a]
    x = a[m].groupby("who").mean()
    y = b[m].groupby("who").mean()
    assert x.index.equals(y.index)
    return add(y - x)


def scope(k):
    if k in skin:
        return "Skin"
    return dict(
        zip(["112366", "92415", "139179", "118243", "287022"], ["Gut", "Gut", "Gut", "Nose", "Fat"])
    ).get(k, "Joint")


def dx(k):
    if k in ["130588", "140684"]:
        return "AD"
    if k in skin or k == "287022":
        return "PsO"
    return {"112366": "CD", "92415": "UC", "139179": "CD", "118243": "AR"}.get(k, "RA")


visits = {
    "24742": 12,
    "45867": 12,
    "97165": 6,
    "172188": 16,
    "198520": 12,
    "112366": 8,
    "92415": 6,
    "139179": 26,
    "118243": 9,
    "287022": 12,
}
vlabels = {"97165": "M6", "118243": "Y3"}


def tag(k):
    return dict(
        study="GSE" + k,
        disease=dx(k),
        tissue=scope(k),
        visit=vlabels.get(k, "W" + str(visits.get(k, 16 if dx(k) == "AD" else 12))),
    )


def summary(per):
    cells = []
    for cat, fn in [
        ("Skin", lambda k: scope(k) == "Skin"),
        ("Gut", lambda k: scope(k) == "Gut"),
        ("Joint", lambda k: scope(k) == "Joint"),
        ("Non-skin", lambda k: scope(k) in ["Gut", "Joint"]),
        ("All three", lambda k: scope(k) in ["Skin", "Gut", "Joint"]),
    ]:
        u = {k: t for k, t in per.items() if fn(k)}
        for c in per["112366"].columns:
            s = {k: y[c].mean() for k, y in u.items() if c in y}
            if len(s) != len(u):
                continue
            r = test(list(s.values()))
            cells.append(
                dict(
                    tissue=cat,
                    program=c,
                    studies=len(s),
                    people=sum(len(u[k]) for k in s),
                    positive=sum(v > 0 for v in s.values()),
                    family="Core" if c in core else "Other",
                    **{k: v for k, v in r.items() if k != "n"},
                )
            )
    return cells


if __name__ == "__main__":
    rows = []
    per = {}
    arms = []
    subjects = {}
    active = {}
    for k, d in skin.items():
        per[k] = add(d["Change"][names + ["Stress"]])
    for k, t in studies.items():
        x, y = pair(k, t, visits[k])
        subjects[k] = (x, y)
        delta0 = delta(x, y)
        per[k] = delta0
        if "Placebo" in t.arm.unique():
            q, r = pair(k, t, visits[k], "Placebo")
            dp = delta(q, r)
            for v in delta0:
                arms.append(
                    dict(
                        **tag(k),
                        program=v,
                        treated=len(delta0),
                        placebo=len(dp),
                        active_mean=delta0[v].mean(),
                        placebo_mean=dp[v].mean(),
                        **diff(delta0[v], dp[v]),
                    )
                )
    armout = out(arms, "arm")
    pd.to_pickle(per, Q / "deltas.pkl")
    pd.to_pickle(subjects, Q / "subjects.pkl")
    for k, d in per.items():
        for v in d:
            rows.append(
                dict(**tag(k), program=v, family="Core" if v in core else "Other", **test(d[v]))
            )
    result = out(rows, "paired", "family")
    print(
        result[result.program.isin(core)]
        .pivot(index=["tissue", "study", "n"], columns="program", values="beta")
        .round(3)
        .to_string()
    )
    s = out(summary(per), "summary", "family")
    print(
        s[s.program.isin(core + ["Stress", "Cytotoxic minus Stress"])][
            ["tissue", "program", "studies", "people", "positive", "beta", "lo", "hi", "q"]
        ]
        .round(4)
        .to_string(index=False)
    )
    print(armout[armout.q < 0.1].round(5).to_string(index=False))
