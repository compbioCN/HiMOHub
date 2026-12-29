from model import *

a, b, c, d = pd.read_pickle(V / "holdout/data/cd.pkl")
u = d[(d.tissue == "blood") & (d.week == 6)]
assert len(u) == u.who.nunique() == 197
matched = u.merge(
    d[(d.week == 6) & d.active.notna()], on="who", suffixes=["_blood", "_biopsy"], validate="1:m"
)
assert (
    matched.m_treatment_group_blood.str.replace("PBO", "Placebo")
    .eq(matched.m_treatment_group_biopsy)
    .all()
)
for col in ["m_age", "m_Sex"]:
    assert matched[col + "_blood"].eq(matched[col + "_biopsy"]).all()
am = pd.read_table(R / "HiMOHub_phase3_final/bulk/array_map.tsv.gz", dtype=str)
mp = am[(am.platform == "GPL13158") & am.symbol.isin(allg)].set_index("feature").symbol
x = read("100833", mp).loc[u.index]
z = (x - x.mean()) / x.std(ddof=0)
s = pd.DataFrame({k: z[z.columns.intersection(v)].mean(axis=1) for k, v in panels.items()})
s = (s - s.mean()) / s.std(ddof=0)
for k, (r, t) in balance.items():
    v = x.IGHG1 - x.IGHA1 if k == "IgG vs IgA" else s[r] - s[t]
    s[k] = (v - v.mean()) / v.std(ddof=0)
s.index = u.who
assert s.index.intersection(b.xs(6, level="week").index).size == 197
s.to_pickle(Q / "blood.pkl")
print(s.shape)
