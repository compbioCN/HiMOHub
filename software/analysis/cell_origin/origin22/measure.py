from extract import *
from scipy import stats as st
import statsmodels.api as sm

assert len(genesets) == 12
signals = [
    ("T", "Effector"),
    ("T", "Residency"),
    ("T", "IFN"),
    ("T", "T17"),
    ("MonoMac", "IFN"),
    ("MonoMac", "Chemokine"),
    ("MonoMac", "Infiltrate"),
    ("Fibroblast", "Inflammatory"),
    ("Fibroblast", "IFN"),
    ("Plasma", "IgG"),
    ("Plasma", "IgA"),
    ("Epithelial", "IFN"),
    ("Epithelial", "Barrier"),
    ("Epithelial", "Repair"),
]


def load(c):
    t = pd.read_pickle(Q / (c + ".pkl"))
    if c == "282122":
        t = t[t.arm == "case"].copy()
        t["state"] = t.inflammation.str[0]
    else:
        m = pd.read_pickle(V / "follow/private/meta.pkl")
        m = m[m.project == "GEO/GSE" + c].set_index("sample_id")
        ids = pd.read_table(P / "units.tsv")
        ids = ids[(ids.project == "GEO/GSE" + c) & (ids.keep > 0)].copy()
        ids["gsm"] = [
            json.loads((S / z).with_name("meta.json").read_text())["name"].split("_")[0]
            for z in ids.matrix
        ]
        assert ids.gsm.nunique() == len(m) == len(ids)
        ids = ids.join(m[["title", "characteristics_json"]], on="gsm", validate="1:1")
        ids["donor"] = ids.title.str.split("_").str[0]
        ids["diagnosis"] = "PsO"
        ids["site"] = "Skin"
        ids["state"] = np.where(ids.title.str.contains("_NL_"), "N", "I")
        ids["treatment"] = np.where(ids.title.str.contains("_postTx_"), "Post", "Pre")
        assert ids.title.str.contains("_LS_|_NL_").all()
        assert ids.loc[ids.treatment == "Post", "title"].str.contains("risankizumab_week28").all()
        assert ids.title.str.contains("_postTx_").equals(
            ids.characteristics_json.str.contains("7 months after")
        )
        assert ids.title.str.contains("_NL_").equals(
            ids.characteristics_json.str.contains("type: NL")
        )
        t = t.join(ids[["state", "treatment", "donor", "site", "diagnosis"]], on="unit")
    t["key"] = t.groupby(["donor", "site", "state", "treatment", "diagnosis"]).ngroup()
    md = t.drop_duplicates("key").set_index("key")[
        ["donor", "site", "state", "treatment", "diagnosis"]
    ]
    tot = t.groupby("key").cells.sum()
    md["cells"] = tot
    count = t.groupby("key").unit.nunique()
    md["libraries"] = count
    if c == "282122":
        assert count.eq(1).all()
    props = {}
    raw = {}
    per = {}
    genes = {}
    lab = ["T", "MonoMac", "Fibroblast", "Plasma", "Epithelial", "DC", "B", "NK"]
    n = t.groupby(["key", "lineage"]).cells.sum().unstack().reindex(columns=lab).fillna(0)
    for lin in lab:
        props[lin] = n[lin] / tot
    for name, lin, pattern in [
        ("Cytotoxic T", "T", "cytotoxic"),
        ("GZMK T", "T", "GZMK"),
        ("Regulatory T", "T", "regulatory"),
        ("IgG plasma", "Plasma", "IgG"),
        ("IgA plasma", "Plasma", "IgA"),
        ("Cycling plasma", "Plasma", "cycling"),
        ("Inflammatory fibroblast", "Fibroblast", "inflammatory"),
        ("IFN monocytes", "MonoMac", "interferon-high"),
        ("Inflammatory monocytes", "MonoMac", "inflammatory"),
        ("C1Q macrophages", "MonoMac", "C1QA"),
    ]:
        b = (
            t[(t.lineage == lin) & t.name.str.contains(pattern)]
            .groupby("key")
            .cells.sum()
            .reindex(md.index, fill_value=0)
        )
        props[name] = b / n[lin].where(n[lin] >= 20)
    for lin, k in signals:
        y = (
            t[t.lineage == lin]
            .groupby("key")
            .sum(numeric_only=True)
            .reindex(md.index, fill_value=0)
        )
        g = genesets[k]
        label = lin + " " + k
        ok = y.cells >= 20
        raw[label] = np.log2(1 + 1e6 * y[g].div(y.depth.where(ok), axis=0)).mean(axis=1)
        per[label] = y[["n_" + j for j in g]].sum(axis=1) / y.cells.where(ok)
        for j in g:
            genes[lin + " " + j] = np.log2(1 + 1e6 * y[j] / y.depth.where(ok))
    props = 100 * pd.DataFrame(props)
    raw = pd.DataFrame(raw)
    per = pd.DataFrame(per)
    z = pd.DataFrame(genes)
    return md, props, raw, per, n, z


def pair(md, c):
    m = md.reset_index()
    if c == "278330":
        m = m[m.state == "I"]
    a = m[m.treatment == "Pre"].merge(
        m[m.treatment == "Post"],
        on=["donor", "site", "diagnosis"],
        suffixes=["", "_after"],
        validate="1:1",
    )
    a["arm"] = a.state + a.state_after if c == "282122" else "Skin"
    a["profiles"] = a.cells + a.cells_after
    a["libs"] = a.libraries + a.libraries_after
    return a


def pull(t, a):
    return t.loc[a.key].reset_index(drop=True), t.loc[a.key_after].reset_index(drop=True)


def test(x):
    x = x.dropna().values
    d = st.ttest_1samp(x, 0)
    return [np.mean(x), *d.confidence_interval(), d.pvalue]


def adjust(v, cols):
    v = v[v.p.notna()].copy()
    v["q"] = v.groupby(cols, dropna=False).p.transform(st.false_discovery_control)
    return v


def analyze():
    rows = []
    data = {}
    decomp = []
    pairs = []
    design = []
    for code in ["282122", "278330"]:
        m, pr, pb, per, n, z = load(code)
        a = pair(m, code)
        print(
            code,
            a.groupby("arm").agg(
                {"key": "size", "donor": "nunique", "libs": "sum", "profiles": "sum"}
            ),
            flush=True,
        )
        for arm, h in a.groupby("arm"):
            design.append(
                [
                    code,
                    arm,
                    h.donor.nunique(),
                    len(h),
                    h.libs.sum(),
                    h.profiles.sum(),
                    h.diagnosis.eq("CD").sum(),
                    h.diagnosis.eq("UC").sum(),
                ]
            )
        base = a[["donor", "site", "arm", "diagnosis"]].copy()
        data[code] = {}
        for key, t in [("Fraction", pr), ("Expression", pb), ("Gene", z)]:
            t0, t1 = pull(t, a)
            r = t0.notna() & t1.notna()
            s0 = t0.where(r)
            s1 = t1.where(r)
            delta = s1 - s0
            data[code][key] = [base, s0, s1, delta]
            for g in t:
                h = base.join(
                    pd.DataFrame({"pre": s0[g], "post": s1[g], "change": delta[g]})
                ).dropna()
                for arm, d in h.groupby("arm"):
                    avg = d.groupby("donor")[["pre", "post", "change"]].mean()
                    if len(avg) < 6 or avg.change.std() == 0:
                        continue
                    rows.append(
                        [
                            code,
                            arm,
                            key,
                            g,
                            len(d),
                            len(avg),
                            avg.pre.mean(),
                            avg.post.mean(),
                            *test(avg.change),
                        ]
                    )
                if code == "282122":
                    for scope, arms in [
                        ("All initially involved", ["II", "IN"]),
                        ("Previously involved vs clear", ["IN", "NN"]),
                    ]:
                        for tp, y in [("Change", "change"), ("Follow-up", "post")]:
                            w = h[h.arm.isin(arms)].copy()
                            if (
                                len(w) == 0
                                or w.groupby("arm")
                                .donor.nunique()
                                .reindex(arms, fill_value=0)
                                .min()
                                < 7
                            ):
                                continue
                            X = pd.get_dummies(
                                w[["site", "diagnosis"]], drop_first=True, dtype=float
                            )
                            X = sm.add_constant(X, has_constant="add")
                            X["target"] = w.arm.eq("IN").astype(float)
                            if np.linalg.matrix_rank(X) < X.shape[1]:
                                continue
                            ww = 1 / w.groupby("donor").donor.transform("size")
                            r = sm.WLS(w[y], X, weights=ww).fit(
                                cov_type="cluster", cov_kwds={"groups": w.donor}, use_t=True
                            )
                            pairs.append(
                                [
                                    "IN vs " + ("II" if "II" in arms else "NN"),
                                    tp,
                                    key,
                                    g,
                                    len(w),
                                    w.donor.nunique(),
                                    r.params.target,
                                    *r.conf_int().loc["target"],
                                    r.pvalues.target,
                                ]
                            )
        t0, t1 = pull(per, a)
        p0, p1 = pull(pr / 100, a)
        for lin, k in signals:
            col = lin + " " + k
            f0 = p0[lin]
            f1 = p1[lin]
            v = pd.DataFrame(
                {
                    "Composition": (f1 - f0) * (t0[col] + t1[col]) / 2,
                    "State": (t1[col] - t0[col]) * (f0 + f1) / 2,
                    "Total": f1 * t1[col] - f0 * t0[col],
                }
            )
            assert np.allclose(v.Composition + v.State, v.Total, equal_nan=True)
            for arm, h in base.join(v).dropna().groupby("arm"):
                a1 = h.groupby("donor")[list(v)].mean()
                if len(a1) < 6:
                    continue
                for kk in v:
                    if a1[kk].std() == 0:
                        continue
                    decomp.append([code, arm, col, kk, len(h), len(a1), *test(a1[kk])])
    pd.to_pickle(data, Q / "paired.pkl")
    export(
        pd.DataFrame(
            design, columns="study arm people pairs libraries profiles CD_pairs UC_pairs".split()
        ),
        "sets",
    )
    export(
        pd.DataFrame(
            [(l, k, "|".join(genesets[k])) for l, k in signals],
            columns=["lineage", "signal", "genes"],
        ),
        "genes",
    )
    main = adjust(
        pd.DataFrame(
            rows,
            columns="study arm measure response segments people before after beta lo hi p".split(),
        ),
        ["study", "measure"],
    )
    comp = adjust(
        pd.DataFrame(
            pairs, columns="contrast time measure response segments people beta lo hi p".split()
        ),
        ["time", "measure"],
    )
    mm = adjust(
        pd.DataFrame(
            decomp, columns="study arm response component segments people beta lo hi p".split()
        ),
        ["study"],
    )
    export(main, "change")
    export(comp, "contrast")
    export(mm, "partition")
    for n, h in [
        ("change", main.query('measure!="Gene"')),
        ("comparison", comp.query('measure!="Gene"')),
        ("split", mm),
    ]:
        print(
            n, h.query("q<.1").sort_values("q").round(3).head(32).to_string(index=False), flush=True
        )


if __name__ == "__main__":
    analyze()
