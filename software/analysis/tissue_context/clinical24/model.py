"""Disentangle surgery-to-endoscopy associations from concurrent endoscopic activity."""

from read import *
import scipy.stats as st
import statsmodels.api as sm
from itertools import combinations


def save(rows, n, by=None):
    a = pd.DataFrame(rows)
    if by:
        a["q"] = a.groupby(by).p.transform(st.false_discovery_control)
    assert a.notna().all().all()
    a.to_csv(O / f"Clinical24_{n}.tsv", index=False, sep="\t", float_format="%.10g")
    return a


def z(a):
    return (a - a.mean()) / a.std(ddof=0)


def scores(y):
    s = (
        pd.read_table(D.parent / "cells23/public/Cell23_genes.tsv")
        .set_index("signature")
        .genes.to_dict()
    )
    names = {
        "Residency": "Residency",
        "T17": "Type 17",
        "Effector": "Effector",
        "IFN": "Interferon",
        "Complement": "C1Q",
        "Chemokine": "CXCL9/10",
        "Infiltrate": "Myeloid stress",
        "Secretory": "Secretory",
        "Inflammatory": "Mediators",
        "Niche": "Niche",
        "Stromal": "Matrix",
        "Stress": "Injury",
    }
    defs = {name: s[k].split("|") for k, name in names.items()}
    diffs = {
        "T cell gap": ("Residency", "Type 17"),
        "Myeloid gap": ("C1Q", "CXCL9/10"),
        "Niche gap": ("Niche", "Mediators"),
        "Matrix gap": ("Matrix", "Mediators"),
    }
    t = pd.DataFrame(index=y.index)
    rows = []
    for name, g in defs.items():
        use = [j for j in g if j in y]
        assert len(use) >= len(g) / 2
        t[name] = z(z(y[use]).mean(axis=1))
        rows.append(
            {
                "marker": name,
                "components": "|".join(use),
                "absent": "|".join(j for j in g if j not in y) or "None",
            }
        )
    for name, (lhs, rhs) in diffs.items():
        t[name] = t[lhs] - t[rhs]
        rows.append(
            {"marker": name, "components": lhs + " minus " + rhs, "absent": "See component rows"}
        )
    save(rows, "markers")
    return t


def contrast(a, b, adjust, group):
    rows = []
    x = sm.add_constant(a[["group"] + adjust].astype(float))
    assert np.linalg.matrix_rank(x) == x.shape[1]
    for j in b:
        f = sm.OLS(b[j], x).fit(cov_type="HC3", use_t=True)
        rows.append(
            dict(
                **group,
                marker=j,
                positive=int(a.group.sum()),
                negative=int((~a.group).sum()),
                beta=f.params.group,
                lo=f.conf_int().loc["group", 0],
                hi=f.conf_int().loc["group", 1],
                p=f.pvalues.group,
            )
        )
    return rows


def paired(b, group):
    rows = []
    for j in b:
        f = st.ttest_1samp(b[j], 0)
        rows.append(
            dict(
                **group,
                marker=j,
                people=len(b),
                beta=b[j].mean(),
                lo=f.confidence_interval().low,
                hi=f.confidence_interval().high,
                p=f.pvalue,
            )
        )
    return rows


def analysis():
    m, y = pd.read_pickle(Q / "data.pkl")
    m["who"] = m.title.str.extract(r"P_(\d+)_")[0]
    m["female"] = m.gender == "Female"
    m["smoker"] = m.smoking == "Yes"
    m["antiTNF"] = m["postoperative anti tnf treatment"] == "Yes"
    m["any"] = m.rutgeertrec.eq("Rec")
    m["moderate"] = m.rutgeerts.isin(["i2a", "i2b", "i3", "i4"])
    m["ileal"] = m.rutgeerts.isin(["i2b", "i3", "i4"])
    a = m[m.location != "Ctrl"]
    assert (
        len(m) == 489
        and a.who.notna().all()
        and a.who.nunique() == 204
        and not a.duplicated(["who", "location"]).any()
    )
    assert (
        a.groupby("who")[["female", "smoker", "antiTNF", "rutgeerts", "rutgeertrec"]]
        .nunique()
        .max()
        .max()
        == 1
    )
    assert (a["any"] == a.rutgeerts.ne("0")).all()
    t = scores(y.loc[a.index])
    df = a.join(t).set_index(["who", "location"])
    m6 = df.xs("M6", level=1)
    pd.to_pickle(df, Q / "paired.pkl")
    mat = {k: df.xs(k, level=1) for k in ["M0I", "M0M", "M6"]}
    stage = {"M0I": "Inflamed", "M0M": "Margin", "M6": "Month 6"}
    outputs = []
    pts = []
    pairedout = []
    traces = []
    for key, d in mat.items():
        for outcome in ["any", "moderate", "ileal"]:
            for model, adj in [("Crude", []), ("Adjusted", ["female", "smoker", "antiTNF"])]:
                outputs += contrast(
                    d.assign(group=d[outcome]),
                    d[t.columns],
                    adj,
                    dict(endpoint=outcome, model=model, tissue=stage[key]),
                )
        for cat, f in d.groupby("rutgeerts"):
            for j in t:
                ci = st.ttest_1samp(f[j], 0).confidence_interval()
                pts.append(
                    dict(
                        tissue=stage[key],
                        grade=cat,
                        marker=j,
                        people=len(f),
                        beta=f[j].mean(),
                        lo=ci.low,
                        hi=ci.high,
                    )
                )
    for name, s0, s1 in [
        ("Endoscopy vs inflamed", "M0I", "M6"),
        ("Endoscopy vs margin", "M0M", "M6"),
        ("Margin vs inflamed", "M0I", "M0M"),
    ]:
        ii = mat[s0].index.intersection(mat[s1].index)
        a = mat[s0].loc[ii]
        b = mat[s1].loc[ii]
        v = b[t.columns] - a[t.columns]
        for outcome in ["any", "moderate", "ileal"]:
            for model, adj in [("Crude", []), ("Adjusted", ["female", "smoker", "antiTNF"])]:
                pairedout += contrast(
                    a.assign(group=a[outcome]),
                    v,
                    adj,
                    dict(endpoint=outcome, model=model, tissue=name),
                )
        for flag, label in [(False, "i0"), (True, "Recurrence")]:
            traces += paired(v[a["any"] == flag], dict(tissue=name, condition=label))
    for label, arr in [("effects", outputs), ("shift", pairedout)]:
        z0 = save(arr, label, ["endpoint", "model"])
        print(label)
        print(
            z0[(z0.endpoint == "any") & (z0.model == "Adjusted") & (z0.q < 0.08)]
            .round(4)
            .to_string(index=False)
        )
    v = save(traces, "changes", ["condition"])
    save(pts, "grades")
    print(
        v[(v.condition == "i0") & (v.tissue != "Margin vs inflamed")]
        .round(4)
        .to_string(index=False)
    )


if __name__ == "__main__":
    analysis()
