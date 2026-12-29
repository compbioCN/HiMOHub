from pathlib import Path
import pandas as pd, numpy as np, gzip, scipy.stats as st, statsmodels.api as sm, collections

D = Path(__file__).resolve().parent
P = D / "public"
Q = D / "private"
R = D.parents[1]
V = R / "tissue_niches"
M = R / "assay_comparisons/methyl"
src = pd.read_pickle(V / "regions/private/manifest.pkl")
T = pd.read_table(V / "landscape/catalog.tsv").set_index("short").genes.str.split("|").to_dict()
atlas = {
    "Stress": "Epithelial stress",
    "Myeloid": "S100 response",
    "IFN": "IFN response",
    "Cytotoxic": "Cytotoxicity",
    "Cornified": "Cornification",
}
count = collections.Counter(g for v in atlas.values() for g in T[v])
panels = {k: [g for g in T[v] if count[g] == 1] for k, v in atlas.items() if k != "Cornified"}
panels.update(
    {
        "Ig": "IGHG1 IGHG2 IGHG3 IGHG4 IGHA1 IGHA2 IGHM JCHAIN MZB1 XBP1".split(),
        "Barrier": "EPCAM CDH1 TJP1 OCLN CLDN3 CLDN4 VIL1 MUC2 KRT20 ALPI".split(),
    }
)
assert max(collections.Counter(sum(panels.values(), [])).values()) == 1


def save(name, rows, by=None):
    t = pd.DataFrame(rows)
    if "p" in t:
        if by:
            t["q"] = t.groupby(by).p.transform(st.false_discovery_control)
        else:
            t["q"] = st.false_discovery_control(t.p)
    t.to_csv(P / (name + ".tsv"), sep="\t", index=False, float_format="%.10g")
    return t


def z(x):
    return (x - x.mean()) / x.std(ddof=0)


def test(d):
    r = st.ttest_1samp(d, 0)
    l, h = r.confidence_interval()
    return dict(n=len(d), beta=d.mean(), se=st.sem(d), lo=l, hi=h, p=r.pvalue)


def compare(a, b):
    t = st.ttest_ind(a, b, equal_var=False)
    l, h = t.confidence_interval()
    return dict(
        n=len(a) + len(b),
        beta=a.mean() - b.mean(),
        se=(a.var() / len(a) + b.var() / len(b)) ** 0.5,
        lo=l,
        hi=h,
        p=t.pvalue,
    )


def path(p):
    return src[src.name.str.contains(p, regex=False)].path.item()
