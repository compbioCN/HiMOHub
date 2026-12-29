"""Measure subtype abundance and expression separately, linking pre/post by participant and exact site."""

from counts import *
from scipy import stats
import statsmodels.api as sm

types = {
    "IgG plasma": ("Plasma", "IgG plasma"),
    "IgA plasma": ("Plasma", "IgA plasma"),
    "Cycling plasma": ("Plasma", "cycling"),
    "C1Q macrophages": ("MonoMac", "C1QA"),
    "FOLR2 macrophages": ("MonoMac", "FOLR2"),
    "Inflammatory monocytes": ("MonoMac", "CXCL8|IL1B"),
    "IL6 fibroblasts": ("Fibroblast", "IL6\\+"),
    "WNT2B fibroblasts": ("Fibroblast", "WNT2B"),
    "MHC II fibroblasts": ("Fibroblast", "HLA-DRA"),
    "CCR6 T": ("T", "CCR6"),
    "TRDC T": ("T", "TRDC"),
    "GZMK T": ("T", "GZMK"),
}
for g in ["IgG", "IgA"]:
    types[g + " dominant"] = ("Plasma", "Heavy chain")
spec = {
    "Plasma": ["IgG", "IgA", "Secretory", "Cycling", "IFN"],
    "MonoMac": [
        "Complement",
        "Chemokine",
        "Infiltrate",
        "Antigen presentation",
        "Scavenging",
        "Lipid handling",
        "IFN",
    ],
    "Fibroblast": ["Stromal", "Inflammatory", "Chemotaxis", "Niche", "IFN", "MMP"],
    "T": ["Residency", "T17", "IFN", "Effector"],
    "Epithelial": ["Stress"],
}
cut = 20


def read_data(code):
    t = pd.read_pickle(Q / (code + ".pkl"))
    if code == "282122":
        t = t.loc[t.arm == "case"].copy()
        t["state"] = t.inflammation.astype(str).str[0]
    elif code == "290220":
        t["donor"] = t.title.astype(str).str.split("-T").str[0]
        t["diagnosis"] = np.where(t.characteristics_json.str.contains("PFD"), "PFD", "CD")
        t["site"] = "Rectum"
        t["treatment"] = "Cross"
        t["state"] = (
            t.characteristics_json.astype(str)
            .str.extract('inflammatory_status: (.*?)"', expand=False)
            .str[0]
        )
        assert not t.state.isna().any() and t.donor.nunique() == 29
    else:
        t["donor"] = t.title.astype(str).str.split("_").str[0]
        t["diagnosis"] = "PsO"
        t["site"] = "Skin"
        t["state"] = np.where(t.title.str.contains("_NL_"), "N", "I")
        t["treatment"] = np.where(t.title.str.contains("_postTx_"), "Post", "Pre")
    cols = ["donor", "site", "treatment", "diagnosis", "state"]
    t["key"] = t.groupby(cols, observed=True).ngroup()
    m = t.drop_duplicates("key").set_index("key")[cols].astype(str)
    assert m.notna().all().all()
    if code != "278330":
        assert t.unit.nunique() == len(m)
    m["cells"] = t.groupby("key").size()
    return t, m


def summarize(code):
    t, m = read_data(code)
    cnt = t.groupby(["key", "lineage"], observed=True).size().unstack().fillna(0).reindex(m.index)
    assert (cnt.sum(axis=1) == m.cells).all()
    heavy = genesets["IgG"] + genesets["IgA"] + genesets["Other Ig"]
    total = t[heavy].sum(axis=1)
    sub = {}
    for name, (parent, s) in types.items():
        if s == "Heavy chain":
            y = t[genesets[name.split()[0]]].sum(axis=1)
            z = (total >= 3) & (y >= 0.8 * total)
        else:
            z = t.name.str.contains(s)
        sub[name] = z & (t.lineage == parent)
    for lineage in spec:
        sub[lineage] = t.lineage == lineage
    f = {}
    all_f = {}
    expr = {}
    ab = {}
    single = {}
    units = {}
    features = list(set(sum(genesets.values(), [])))
    for k, mask in sub.items():
        line = types[k][0] if k in types else k
        u = t[mask]
        n = u.groupby("key").size().reindex(m.index, fill_value=0)
        units[k] = n
        if k in types:
            v = cnt[line].where(cnt[line] >= cut)
            f[k] = 100 * n / v
        all_f[k] = 100 * n / m.cells
        a = u.groupby("key")[["depth"] + features].sum().reindex(m.index)
        v = np.log2(1 + 1e6 * a[features].div(a.depth.where(n >= cut), axis=0))
        for sig in spec[line]:
            g = genesets[sig]
            expr[k + " / " + sig] = v[g].mean(axis=1)
            if line == "Plasma" and sig in ["IgG", "IgA"]:
                c = u[g].sum(axis=1) / u.depth * 10000
                ab[k + " / " + sig] = c.groupby(u.key).mean().reindex(m.index).where(n >= cut)
                if k == "Plasma":
                    for j in g:
                        single[j] = v[j]
        if line == "T":
            expr[k + " / Gap"] = expr[k + " / Residency"] - expr[k + " / T17"]
    f["IgG to IgA"] = np.log2((units["IgG dominant"] + 0.5) / (units["IgA dominant"] + 0.5)).where(
        units["Plasma"] >= cut
    )
    f["IgG to IgA labeled"] = np.log2(
        (units["IgG plasma"] + 0.5) / (units["IgA plasma"] + 0.5)
    ).where(units["Plasma"] >= cut)
    plasma = t[t.lineage == "Plasma"]
    for min_umi, spec_frac in [(1, 0.5), (10, 0.9)]:
        for k in ["IgG", "IgA"]:
            y = plasma[genesets[k]].sum(axis=1)
            ok = (total.loc[y.index] >= min_umi) & (y > spec_frac * total.loc[y.index])
            f[k + " alternative " + str(min_umi)] = (
                100
                * ok.groupby(plasma.key).sum().reindex(m.index)
                / cnt.Plasma.where(cnt.Plasma >= cut)
            )
    parts = {}
    for group in ["IgG", "IgA"]:
        j = group + " dominant"
        y = plasma[genesets[group]].sum(axis=1) / plasma.depth * 1e4
        z = sub[j].loc[y.index]
        by = plasma.key
        for yes, lab in [(z, "Dominant"), (~z, "Other")]:
            parts[group + " " + lab + " mean"] = y.where(yes).groupby(by).mean()
            parts[group + " " + lab + " fraction"] = yes.groupby(by).mean()
            parts[group + " " + lab + " count"] = yes.groupby(by).sum()
    if code == "282122":
        # Check absolute heavy-chain marker intensity, conditional on isotype and subtype.
        print(
            "Heavy chain coverage",
            pd.DataFrame(
                {g: sub[g].loc[plasma.index] for g in ["IgG dominant", "IgA dominant"]}
            ).sum(),
            len(plasma),
        )
    sets = {
        x: pd.DataFrame(y).reindex(m.index)
        for x, y in [
            ("Parent", f),
            ("All", all_f),
            ("Expression", expr),
            ("CP10K", ab),
            ("Isotypes", single),
        ]
    }
    pd.to_pickle(
        (m, sets, pd.DataFrame(units), pd.DataFrame(parts).reindex(m.index)),
        Q / ("scores" + code + ".pkl"),
    )


def pair(m):
    a = m.reset_index()
    if a.site.eq("Skin").all():
        a = a[a.state == "I"]
    x = a[a.treatment == "Pre"].merge(
        a[a.treatment == "Post"],
        on=["donor", "diagnosis", "site"],
        suffixes=("", "_end"),
        validate="1:1",
    )
    x["history"] = x.state + x.state_end if not a.site.eq("Skin").all() else "Skin"
    return x


def extract(p, u):
    b = u.reindex(p.key).set_axis(p.index)
    y = u.reindex(p.key_end).set_axis(p.index)
    return b.where(y.notna()), y.where(b.notna())


def load(code):
    return pd.read_pickle(Q / ("scores" + code + ".pkl"))


if __name__ == "__main__":
    for code in ["282122", "290220", "278330"]:
        summarize(code)
    export(
        pd.DataFrame(
            [[k, "|".join(v)] for k, v in genesets.items()], columns=["signature", "genes"]
        ),
        "genes",
    )
    export(
        pd.DataFrame(
            [[k, v[0], v[1]] for k, v in types.items()], columns=["class", "lineage", "match"]
        ),
        "classes",
    )
