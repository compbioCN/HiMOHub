"""Evaluate the ileal endoscopy analogue in a second study, without pooling unlike outcomes."""

from gut import *
from clinical22.inspect_meta import m, src

acc = "GSE112366"
a = pd.read_pickle(Q / "external.pkl")[1]["112366"].copy()
s = m[m.project == "GEO/" + acc].set_index("sample_id").loc[a.index]
assert s.platform.nunique() == 1
genes = "DUOX2 DUOXA2 LCN2 REG1A REG1B".split()
am = pd.read_table(R / "HiMOHub_phase3_final/bulk/array_map.tsv.gz", dtype=str)
mp = am[am.platform.eq(s.platform.iloc[0]) & am.symbol.isin(genes)].set_index("feature").symbol
assert mp.index.is_unique
with gzip.open(src[src.projects == "GEO/" + acc].original_path.iloc[0], "rt") as f:
    for l in f:
        if l.startswith("!series_matrix_table_begin"):
            break
    x = pd.read_table(f, index_col=0, comment="!")
x.index = x.index.astype(str)
v = x.groupby(mp).median().T.loc[a.index, genes]
assert v.notna().all().all()
a["injury"] = z(z(v, a.visit == 0).mean(axis=1), a.visit == 0)
w = a.pivot(index="who", columns="visit", values="severity")
d = a[a.visit.eq(8)].set_index("who").join(w).dropna(subset=[0, 8])
d = d[d[8] == 0].copy()
d["history"] = (d[0] > 0).astype(float)
d["active"] = d.arm.eq("Active").astype(float)
d.to_pickle(Q / "endoscopy.pkl")
x = sm.add_constant(d[["history", "active"]])
model = sm.OLS(d.injury, x).fit(cov_type="HC3", use_t=True)
d0, d1 = [t for _, t in d.groupby("history")]
e0, e1 = d0[44].dropna(), d1[44].dropna()
p = stats.fisher_exact([[(y > 0).sum(), (y == 0).sum()] for y in [e0, e1]]).pvalue
res = pd.DataFrame(
    [
        [
            acc,
            "Induction W8",
            "Epithelial injury (SD)",
            len(d0),
            len(d1),
            d0.injury.mean(),
            d1.injury.mean(),
            model.params.history,
            *model.conf_int().loc["history"],
            model.pvalues.history,
        ],
        [
            acc,
            "Maintenance W44",
            "Ileal SES-CD above zero (count)",
            len(e0),
            len(e1),
            (e0 > 0).sum(),
            (e1 > 0).sum(),
            np.nan,
            np.nan,
            np.nan,
            p,
        ],
    ],
    columns="study time outcome consistently_zero_n became_zero_n consistently_zero became_zero adjusted_gap lo hi p".split(),
)
res["q"] = stats.false_discovery_control(res.p)
print(out(res, "endoscopy").to_string(index=False))
