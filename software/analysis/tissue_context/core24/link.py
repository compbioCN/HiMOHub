"""Reconcile study supplement 1 with every GEO aliquot and named reference selection."""

from pathlib import Path
import pandas as pd, numpy as np, json
from scipy import stats
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests

D = Path(__file__).resolve().parent
W = D.parent
R = W.parent
Q = D / "private"
P = D / "public"


def write(t, label, by=None, pre="Recovery24"):
    if "p" in t:
        t["q"] = (
            t.groupby(by).p.transform(stats.false_discovery_control)
            if by
            else stats.false_discovery_control(t.p)
        )
    t.to_csv(P / (pre + "_" + label + ".tsv"), sep="\t", index=False, float_format="%.10g")
    return t


def link():
    x = pd.read_excel(Q / "TAURUS.xlsx", 5).set_index("sample_id")
    ids = pd.read_table(W / "perstudy/units.tsv")
    ids = ids[ids.project.eq("GEO/GSE282122")]
    meta = pd.read_pickle(W / "follow/private/meta.pkl")
    a = meta[meta.project.eq("GEO/GSE282122")].set_index("sample_id")
    k = pd.DataFrame(
        [
            json.loads((R / "reference_atlas" / c).with_name("meta.json").read_text())
            for c in ids.matrix
        ],
        index=ids.index,
    )
    keys = a.loc[k.gsm].title.str.replace("-reup", "")
    assert len(k) == keys.nunique() == len(x) == 216 and set(keys) == set(x.index)
    w = x.loc[keys].set_axis(k.index)
    assert (k.inflammation == w.Inflammation).all() and k.site.eq(w.Site).all()
    assert (
        w.groupby(k.donor).Patient.nunique().max()
        == k.groupby(w.Patient).donor.nunique().max()
        == 1
    )
    w = w[k.arm == "case"].copy()
    k = k.loc[w.index]
    assert w.Treatment.eq(k.treatment).all() and w.Disease.eq(k.diagnosis).all()
    fs = []
    for sheet in [2, 3]:
        d = pd.read_excel(Q / "TAURUS.xlsx", sheet).query('Treatment=="Post"').copy()
        d["Clear_scope"] = (
            (d.Ulcer_status == "No_Ulcer").where(d.Ulcer_status.notna())
            if sheet == 2
            else d.UCEIS_total.eq(0).where(d.UCEIS_total.notna())
        )
        fs.append(d)
    f = pd.concat(fs).set_index("Patient")
    assert f.index.is_unique
    w = w.join(
        f[["Remission", "Nancy", "Clear_scope", "SSCAI", "HBI", "UCEIS_total", "Ulcer_status"]],
        on="Patient",
    )
    w["R"] = w.Remission.eq("Remission").astype(float).where(w.Remission.notna())
    w["Hist"] = w.Nancy.le(1).astype(float).where(w.Nancy.notna())
    w["Endo"] = pd.to_numeric(w.Clear_scope)
    w["Both"] = w.Hist.mul(w.Endo)
    w["donor"] = k.donor
    m, t, n, c = pd.read_pickle(W / "cells23/private/scores282122.pkl")
    w.index.name = "unit"
    meta = w.reset_index().set_index(["donor", "Site", "Treatment"])
    a = meta.loc[pd.MultiIndex.from_frame(m[["donor", "site", "treatment"]])].set_axis(m.index)
    assert m.diagnosis.eq(a.Disease).all() and m.state.eq(a.Inflammation.str[0]).all()
    assert len(a) == len(w) == 204
    y = m.join(
        a[
            [
                "unit",
                "R",
                "Hist",
                "Endo",
                "Both",
                "Nancy",
                "Inflammation_score",
                "HBI",
                "SSCAI",
                "UCEIS_total",
            ]
        ]
    )
    print(pd.crosstab([y.diagnosis, y.treatment, y.state], y.R, dropna=False))
    x = y.reset_index()
    pairs = x[x.treatment == "Pre"].merge(
        x[x.treatment == "Post"],
        on=["donor", "diagnosis", "site"],
        suffixes=("", "_end"),
        validate="1:1",
    )
    pairs["history"] = pairs.state + pairs.state_end
    assert len(pairs) == 88
    assert pairs.Nancy.equals(pairs.Nancy_end)
    for i in ["R", "Hist", "Endo", "Both"]:
        print(
            i,
            pairs.groupby(["history", i], dropna=False)
            .donor.agg(["size", "nunique"])
            .T.to_string(),
        )
    print(
        pairs.drop_duplicates("donor")
        .groupby(["diagnosis", "R", "Hist", "Endo"], dropna=False)
        .size()
    )
    for code, k0, z in pd.read_pickle(W / "cells23/private/matched.pkl"):
        if code == "282122":
            assert np.array_equal(z.key_end, pairs.loc[z.index, "key_end"])
    pd.to_pickle([y, pairs], Q / "link.pkl")


if __name__ == "__main__":
    link()
