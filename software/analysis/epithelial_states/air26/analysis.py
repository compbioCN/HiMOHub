"""Randomized airway epithelial endpoint, source-independent marker panels and external disease contrasts."""

from extract import *


def save(x, k, by=None):
    z = pd.DataFrame(x).copy()
    if by is not None:
        z["q"] = (
            z.groupby(by).p.transform(stats.false_discovery_control)
            if by
            else stats.false_discovery_control(z.p)
        )
    z.to_csv(O / f"Air26_{k}.tsv", sep="\t", index=False, float_format="%.10g")
    return z


def read(k):
    return pd.read_table(O / f"Air26_{k}.tsv")


def data():
    coll = []
    for k in ["GSE4302", "GSE179156", "GSE41861", "GSE64913"]:
        m, z = pd.read_pickle(Q / (k + ".pkl"))
        t = m.title.str.upper()
        s = m.characteristics_json
        if k == "GSE4302":
            m["site"] = "Bronchial"
            m["key"] = t.str.replace("SAGEA2", "SAGEA", regex=False)
            m["state"] = np.select(
                [s.str.contains(c) for c in ["Flovent", "Placebo", "baseline", "Healthy control"]],
                ["Fluticasone", "Placebo", "Baseline", "Healthy"],
                default="Smoking",
            )
            arm = m[m.state.isin(["Fluticasone", "Placebo"])].set_index("key").state
            m["arm"] = m.key.map(arm).fillna("Other")
            assert set(arm.index) <= set(m[m.state == "Baseline"].key)
            assert m.query("state=='Baseline' and arm!='Other'").shape[0] == 32
        if k == "GSE179156":
            m["site"] = "Large airway"
            m["key"] = t.str.split("_").str[0]
            m["state"] = np.select(
                [s.str.contains(c) for c in ["treatment: off", "treatment: on"]],
                ["Off ICS", "On ICS"],
                default="Healthy",
            )
            assert t.str.contains("_NS_").equals(m.state.eq("Healthy"))
        if k == "GSE64913":
            m["site"] = np.where(t.str.contains("CENTRAL"), "Central", "Peripheral")
            m["key"] = t.str.split("_").str[-1]
            m["state"] = np.where(t.str.startswith("SEVERE"), "Severe", "Healthy")
        if k == "GSE41861":
            m["site"] = np.where(t.str.startswith("NS_"), "Nasal", "Bronchial")
            m["key"] = t.str.split("_").str[-1]
            m["state"] = np.where(s.str.contains("disease: Asthma"), "Asthma", "Healthy")
        m["study"] = k
        assert not m.duplicated(["key", "state", "site"]).any()
        if k != "GSE4302":
            assert m.groupby("key").state.nunique().max() == 1
        coll.append((m, z))
    m = pd.concat([a for a, _ in coll]).fillna("Other")
    z = pd.concat([b for _, b in coll], join="inner")
    assert z.index.equals(m.index) and z.index.is_unique
    keep = ~m.state.eq("Smoking")
    z = z[keep]
    m = m[keep]
    save(
        m.groupby(["study", "site", "state", "arm"]).size().rename("profiles").reset_index(),
        "scope",
    )
    return m, z


def markers():
    sets = {
        "Type 2 trio": "POSTN CLCA1 SERPINB2",
        "Steroid response": "FKBP5 TSC22D3 KLF9 DUSP1 PER1 ZBTB16",
        "Goblet secretion": "MUC5AC SPDEF AGR2 FOXA3 BPIFB1 TFF3",
        "Club secretion": "SCGB1A1 SCGB3A1 SCGB3A2 CYP2F1 KLF5",
        "Ciliary assembly": "FOXJ1 RFX2 RFX3 DNAH5 DNAI1 DNALI1 TPPP3",
        "Reactive keratins": "KRT6A KRT6B KRT6C KRT16 KRT17",
        "Basal keratins": "KRT5 KRT14 KRT15 KRT19",
        "Junction proteins": "CLDN1 CLDN4 TJP1 OCLN CDH1 DSG1 DSC1",
        "Inflammatory RNA": "IL1B CXCL9 CXCL10 CCL20 CXCL1 CXCL8 IL6 IL22 IL17A CCL17 CCL22",
        "Eosinophil signals": "CCL26 CCL24 CCL11 CLC SIGLEC8 RNASE2",
        "Extracellular matrix": "COL1A1 COL1A2 COL3A1 COL6A1 COL6A2 FN1 DCN",
        "IgE receptors": "FCER1A MS4A2 FCER1G CD23",
        "Mast cell RNA": "CPA3 TPSAB1 TPSB2 HDC KIT CMA1",
        "Antigen display": "HLA-DRA HLA-DPA1 HLA-DPB1 HLA-DRB1 CD74 CIITA",
        "T cell markers": "CD3D CD3E CD3G CD247 CD2 TRBC1 TRBC2 CD7",
    }
    sets = {k: v.split() for k, v in sets.items()}
    a = pd.read_table(W / "landscape/catalog.tsv").set_index("short").genes.str.split("|").to_dict()
    return {**{k: ("Panel", v) for k, v in sets.items()}, **{k: ("Atlas", v) for k, v in a.items()}}


def test(t, s=None):
    if s is None:
        y = stats.ttest_1samp(t, 0)
        n2 = 0
        b = t.mean()
    else:
        y = stats.ttest_ind(t, s, equal_var=False)
        n2 = len(s)
        b = t.mean() - s.mean()
    return [len(t), n2, b, *y.confidence_interval(), y.pvalue]


def freeze(m, z):
    # Unweighted signed Stouffer across three external bronchial asthma contrasts.
    external = [
        ("GSE41861", "Bronchial", "Asthma"),
        ("GSE179156", "Large airway", "Off ICS"),
        ("GSE64913", "Central", "Severe"),
    ]
    r = {}
    p = []
    for k, u, g in external:
        a = z[(m.study == k) & (m.site == u) & (m.state == g)]
        b = z[(m.study == k) & (m.site == u) & (m.state == "Healthy")]
        s = stats.ttest_ind(a, b, equal_var=False)
        r[k + "_delta"] = (a.mean() - b.mean()).values
        r[k + "_p"] = s.pvalue
        p.append(stats.norm.isf(s.pvalue / 2) * np.sign(s.statistic))
    x = pd.DataFrame(r)
    x["gene"] = z.columns
    x = x[np.isfinite(x.values[:, :6].astype(float)).all(1)].copy()
    t = np.array(p)[:, x.index]
    x["z"] = t.sum(0) / np.sqrt(3)
    x["p"] = 2 * stats.norm.sf(np.abs(x.z))
    x["q"] = stats.false_discovery_control(x.p)
    x["coherent"] = np.abs(np.sign(t).sum(0)) == 3
    top = x[x.coherent & ~x.gene.isin(["POSTN", "CLCA1", "SERPINB2"])].sort_values("z")
    up = top.tail(20).iloc[::-1].gene.tolist()
    down = top.head(20).gene.tolist()
    x["panel"] = np.select(
        [x.gene.isin(up), x.gene.isin(down)],
        ["External high", "External low"],
        default="Unselected",
    )
    x.to_pickle(Q / "genome.pkl")
    save(x[x.panel != "Unselected"].sort_values("z", ascending=False), "external")
    print("External high", up, "low", down)
    return {"External high": ("Transfer", up), "External low": ("Transfer", down)}


def scores(m, z):
    g = markers()
    g.update(freeze(m, z))
    gs = []
    p = {}
    groups = {}
    for k, (family, sign) in g.items():
        have = sorted(set(sign) & set(z))
        if len(have) < (6 if family == "Atlas" else 3):
            continue
        p[k] = have
        groups[k] = family
        gs.append([k, family, len(have), ", ".join(have)])
    save(pd.DataFrame(gs, columns=["feature", "family", "size", "genes"]), "panels")
    a = []
    for _, s in m.groupby(["study", "site"]):
        ref = s.index[~s.state.isin(["Fluticasone", "Placebo"])]
        X = (z.loc[s.index] - z.loc[ref].mean()) / z.loc[ref].std().clip(lower=0.001)
        b = pd.DataFrame({k: X[v].mean(1) for k, v in p.items()})
        b["External axis"] = (b["External high"] - b["External low"]) / 2
        groups["External axis"] = "Transfer"
        b = (b - b.loc[s.index[s.state == "Healthy"]].mean()) / b.loc[ref].std()
        a.append(b)
    y = pd.concat(a).loc[m.index]
    assert np.isfinite(y.values).all()
    return y, groups


def trial(m, y, groups):
    a = m[m.study.eq("GSE4302")]

    def sub(k, h=None):
        t = a[a.state.eq(k)]
        if h:
            t = t[t.arm.eq(h)]
        return y.loc[t.index].set_axis(t.key)

    c = sub("Healthy")
    B = sub("Baseline")
    F = sub("Fluticasone")
    P = sub("Placebo")
    f = sub("Baseline", "Fluticasone").loc[F.index]
    p = sub("Baseline", "Placebo").loc[P.index]
    assert len(f) == 19 and len(p) == 13
    pd.to_pickle((c, f, F, p, P), Q / "trial.pkl")
    x = {
        "All baseline": (B, c),
        "Trial baseline": (pd.concat([f, p]), c),
        "Active baseline": (f, c),
        "Active week 1": (F, c),
        "Placebo baseline": (p, c),
        "Placebo week 1": (P, c),
        "Active change": (F - f, None),
        "Placebo change": (P - p, None),
        "Treatment contrast": (F - f, P - p),
    }
    res = []
    for contrast, (t, s) in x.items():
        for k in t:
            res.append([contrast, groups[k], k, *test(t[k], s[k] if s is not None else None)])
    t = save(
        pd.DataFrame(res, columns="contrast family feature n1 n2 beta lo hi p".split()),
        "trajectories",
        ["contrast", "family"],
    )
    print(
        t.query(
            "contrast in ['Active week 1','Treatment contrast','Active change','Trial baseline']"
        )
        .sort_values("p")
        .groupby("contrast")
        .head(6)
        .sort_values(["contrast", "p"])
        .round(4)
        .to_string(index=False)
    )


if __name__ == "__main__":
    m, z = data()
    y, groups = scores(m, z)
    pd.to_pickle((m, y, groups), Q / "scores.pkl")
    trial(m, y, groups)
