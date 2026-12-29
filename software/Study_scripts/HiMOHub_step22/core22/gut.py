"""Compare the same named intestinal segment at each visit."""

from pathlib import Path
import numpy as np, pandas as pd, gzip, sys
from scipy import stats
from collections import Counter
import statsmodels.api as sm

D = Path(__file__).resolve().parent
Q = D / "private"
U = D / "public"
R = D.parents[1]
V = R / "HiMOHub_step21"
data = V / "phenotype/private"
key = ["who", "site", "week"]
cat = pd.read_table(V / "landscape/catalog.tsv").set_index("short").genes.str.split("|").to_dict()
base = {
    "Myeloid": "S100 response",
    "Cytotoxic": "Cytotoxicity",
    "IFN": "IFN response",
    "Colonic": "Colonic epithelium",
    "Matrix": "Matrix turnover",
    "Homing": "CCL19 / CXCL13",
    "Early": "Early response",
    "IDO": "IL4I1 / IDO1",
}
spec = {k: cat[t] for k, t in base.items()}
spec.update(
    {
        "Epithelial injury": "DUOX2 DUOXA2 LCN2 REG1A REG1B CXCL1 S100A8 S100A9".split(),
        "Ig": "IGHA1 IGHG1 IGHM JCHAIN".split(),
    }
)
extra = {
    "Effector": "GZMA GZMB GZMH PRF1 GNLY CCL5",
    "T markers": "CD3D CD3E CD3G CD247 CD2 TRBC1 TRBC2 CD7",
    "Retention": "ITGAE ITGA1 ZNF683 CXCR6 CD69",
    "Epithelial": "EPCAM KRT8 KRT18 KRT19",
    "MNP": "TYROBP FCER1G CSF1R AIF1 LST1",
    "ISG": "IFI44L OAS1 OAS3 IFIT1 IFIT3 ISG15 MX1 STAT1",
    "Plasma": "MZB1 XBP1 JCHAIN SDC1 TNFRSF17",
    "Transport": "SLC26A3 AQP8 CA1 GUCA2A ALPI MS4A12 KRT20",
}
freq = Counter(sum(spec.values(), []))
spec = {k: [g for g in v if freq[g] == 1] for k, v in spec.items()}
spec.update({k: t.split() for k, t in extra.items()})
names = list(spec)
states = ["Clear", "New", "Resolved", "Persistent"]


def out(d, k, cols=None, by=None):
    if cols:
        d = pd.DataFrame(d, columns=cols.split())
    if by:
        d["q"] = d.groupby(by).p.transform(stats.false_discovery_control)
    d.to_csv(U / ("Bowel_" + k + ".tsv"), sep="\t", float_format="%.10g", index=False)
    return d


def z(x, ref):
    return (x - x[ref].mean()) / x[ref].std(ddof=0)


def load():
    s1, s2 = pd.read_pickle(data / "transfer.pkl")
    x = pd.read_pickle(data / "UMI.pkl")
    assert x.index.equals(s2.index)
    d = pd.read_pickle(V / "holdout/data/cd.pkl")[-1]
    d = d[d.active.notna()].copy()
    am = pd.read_table(R / "HiMOHub_phase3_final/bulk/array_map.tsv.gz", dtype=str)
    ref = (
        am[am.platform.eq(d.platform.unique().item()) & am.symbol.isin(sum(spec.values(), []))]
        .set_index("feature")
        .symbol
    )
    assert ref.index.is_unique
    mf = pd.read_pickle(V / "regions/private/manifest.pkl")
    with gzip.open(mf[mf.name.eq("GSE100833_series_matrix.txt.gz")].path.item(), "rb") as stream:
        for l in stream:
            if l.startswith(b"!series_matrix_table_begin"):
                break
        E = pd.read_table(stream, index_col=0, comment="!")
    b = E.groupby(ref).median().T.loc[d.index]
    m = d[key + ["active"]].join(b)
    m = m[m.groupby(key).active.transform("nunique").eq(1)].groupby(key).mean().reset_index()
    pd.testing.assert_frame_equal(m[key + ["active"]], s1[key + ["active"]])
    tt = ["study", "dx", "active"] + key
    a = s1[tt].copy()
    a["sequence"] = a.merge(
        d[["who", "week", "m_treatment_group"]].drop_duplicates(),
        on=["who", "week"],
        validate="m:1",
    ).m_treatment_group
    h = s2[tt].copy()
    h["sequence"] = "Anti-TNF"
    genes = set(g for v in spec.values() for g in v)
    for y, r in [(m, a), (x, h)]:
        genes &= set(y.columns[y.notna().all()]) & set(
            y.select_dtypes("number").loc[r.week == 0].std().loc[lambda e: e > 0.05].index
        )
    genes = sorted(genes)
    maps = {k: [g for g in v if g in genes] for k, v in spec.items()}
    assert min(map(len, maps.values())) >= 3
    out(
        [[k, len(spec[k]), len(v), "|".join(v)] for k, v in maps.items()],
        "genes",
        "program candidates shared genes",
    )
    for t, y in [(a, m), (h, x)]:
        ref = t.week == 0
        v = z(y[genes], ref)
        t[names] = z(pd.DataFrame({k: v[g].mean(1) for k, g in maps.items()}), ref)
        assert np.isfinite(t[names]).all().all()
    pd.to_pickle([a, h], Q / "measurements.pkl")


def frames():
    for df in pd.read_pickle(Q / "measurements.pkl"):
        b = df[df.week == 0].copy()
        for w, f in df[df.week != 0].groupby("week"):
            e = f.merge(
                b, on=["who", "site", "dx", "study"], suffixes=("", "_base"), validate="1:1"
            )
            e["group"] = (e.active_base * 2 + e.active).astype(int).map(dict(enumerate(states)))
            e["phase"] = str(w) if w > 1 else "Post"
            e["exposure"] = np.where(
                e.sequence == "Anti-TNF",
                True,
                np.where(w == 6, e.sequence.str.startswith("Ust"), e.sequence.eq("Ust_Ust")),
            )
            e[names] = e[names].astype(float)
            yield f.study.iat[0], e.phase.iat[0], e


def tests(d):
    r = stats.ttest_1samp(d, 0)
    return [len(d), d.mean(), *r.confidence_interval(), r.pvalue]


def analyze():
    counts = []
    rows = []
    contrasts = []
    matched = []
    adj = []
    for acc, w, e in frames():
        for scope, t0 in [("All", e), ("Active", e[e.exposure])]:
            if scope == "Active" and w == "Post":
                continue
            for group, t in t0.groupby("group"):
                g = t.groupby("who")
                n = g.ngroups
                counts.append([acc, w, scope, group, len(t), n])
                if n < 5:
                    continue
                a = g[names].mean()
                b = g[[k + "_base" for k in names]].mean().set_axis(names, axis=1)
                v = a - b
                for k in names:
                    rows.append(
                        [acc, w, scope, group, k, len(t), b[k].mean(), a[k].mean(), *tests(v[k])]
                    )
                for u, y in [
                    ("Cytotoxic", "Myeloid"),
                    ("Cytotoxic", "IFN"),
                    ("IFN", "Myeloid"),
                    ("Effector", "T markers"),
                    ("Cytotoxic", "Epithelial injury"),
                    ("Ig", "Epithelial injury"),
                    ("Retention", "T markers"),
                    ("IDO", "Epithelial injury"),
                ]:
                    contrasts.append(
                        [acc, w, scope, group, u + " vs " + y, len(t), *tests(v[u] - v[y])]
                    )
            if scope != "All":
                continue
            for group, ref in [
                ("Resolved", "Clear"),
                ("Persistent", "Clear"),
                ("Persistent", "Resolved"),
            ]:
                t = t0[t0.group.isin([group, ref])].copy()
                both = t[t.groupby("who").group.transform("nunique") > 1]
                for phase in ["Baseline", "Follow", "Change"]:
                    u = t[names]
                    b = t[[k + "_base" for k in names]].set_axis(names, axis=1)
                    y = {"Baseline": b, "Follow": u, "Change": u - b}[phase]
                    z0 = y.loc[both.index].groupby([both.who, both.group]).mean()
                    if len(z0) >= 10:
                        dif = z0.xs(group, level=1) - z0.xs(ref, level=1)
                        for k in names:
                            matched.append([acc, w, phase, group, ref, k, *tests(dif[k])])
                    if phase == "Baseline":
                        continue
                    xx = pd.get_dummies(t.site, drop_first=True, dtype=float)
                    xx["contrast"] = (t.group == group).astype(float)
                    if t.dx.nunique() > 1:
                        xx["uc"] = t.dx.eq("UC").astype(float)
                    if w != "Post":
                        xx["induction"] = t.sequence.str.startswith("Ust").astype(float)
                    if w == "22":
                        xx["maintenance"] = t.sequence.str.endswith("Ust").astype(float)
                    xx = sm.add_constant(xx, has_constant="add")
                    assert np.linalg.matrix_rank(xx) == xx.shape[1]
                    for k in names:
                        r = sm.WLS(
                            y[k], xx, weights=1 / t.groupby("who").site.transform("size")
                        ).fit(cov_type="cluster", cov_kwds={"groups": t.who}, use_t=True)
                        adj.append(
                            [
                                acc,
                                w,
                                phase,
                                group,
                                ref,
                                k,
                                len(t),
                                t.who.nunique(),
                                r.params.contrast,
                                *r.conf_int().loc["contrast"],
                                r.pvalues.contrast,
                            ]
                        )
    out(counts, "tracking", "study visit scope course segments people")
    a = out(
        rows,
        "change",
        "study visit scope course program segments baseline later people beta lo hi p",
        ["scope", "course"],
    )
    c = out(
        contrasts,
        "divergence",
        "study visit scope course contrast segments people beta lo hi p",
        ["scope", "course"],
    )
    h = out(
        matched,
        "paired",
        "study visit time course reference program people beta lo hi p",
        ["time", "course", "reference"],
    )
    d = out(
        adj,
        "residual",
        "study visit time course reference program segments people beta lo hi p",
        ["time", "course", "reference"],
    )
    for v in [a, c, d, h]:
        print(v[(v.course == "Resolved")].sort_values("p").head(8).round(4).to_string(index=False))


if __name__ == "__main__":
    load()
    analyze()
