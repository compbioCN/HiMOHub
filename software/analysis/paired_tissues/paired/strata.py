from pathlib import Path
import pandas as pd, numpy as np
from scipy import stats as st

W = Path(__file__).resolve().parent
local = pd.read_pickle(W / "local/scores.pkl")[0]
prof = pd.read_table(W / "public/profiles.tsv").query("time=='index'").set_index("study")
out = []
for label, t in local.items():
    assert t.index.is_unique
    d = pd.DataFrame(
        dict(
            study=label,
            source_unit=t.index,
            local_score=t.l,
            blood_score=t.b,
            local_fractional_rank=(t.l.rank() - 0.5) / len(t),
            blood_fractional_rank=(t.b.rank() - 0.5) / len(t),
            flag=t.high & t.low,
        )
    )
    assert d.flag.sum() == prof.loc[label, "local_high_blood_low"]
    d["circulating_assay"] = "Serum proteins" if label.startswith("IBDome") else "Blood RNA"
    d["matched"] = "Donor only" if label.startswith("IBDverse") else "Visit"
    out.append(d.reset_index(drop=True))
df = pd.concat(out, ignore_index=True)
assert len(df) == 382
for tag, tab in [("index_scores", df), ("local_high_circulation_low", df[df.flag])]:
    path = W / "local" / (tag + ".tsv")
    tab.to_csv(path, index=False, sep="\t")
    path.chmod(0o600)
print(df.groupby("study").flag.agg(["size", "sum"]))
d = local["IBDverse CD"]
d = d[d.low].copy()
from study import model as m
import re

V = W.parents[1] / "program_catalog/phenotype"
info = pd.read_table(V / "cell_meta.tsv", dtype={"dx": str})
g = info[
    (info.dx == "02.01")
    & info.p.str.startswith("0e5c75")
    & (info.tissue == "ileum")
    & info.donor.isin(d.index)
]
target = g.pivot(index="donor", columns="cluster", values="dn").loc[
    d.index, ["Total", "MonoMac", "T"]
]
a = np.load(W.parent / "study/index/10/index.npz")
sel = np.isin(a["group"], [0, 1])
counts = pd.crosstab(a["unit"][sel], a["lineage"][sel])
counts.columns = np.array(m.key(10, "lineage"))[counts.columns]
anchor = pd.MultiIndex.from_arrays(
    [counts.sum(axis=1), counts["Monocytes / macrophages"], counts["T cells"]]
)
assert anchor.is_unique
pos = anchor.get_indexer(pd.MultiIndex.from_frame(target))
assert (pos >= 0).all() and len(set(pos)) == len(d)
counts = counts.iloc[pos].set_axis(d.index)
fractions = counts.div(counts.sum(axis=1), axis=0)
assert np.isclose(fractions["Monocytes / macrophages"], d.MonoMac_share).all()
r = []
for k in fractions.columns:
    p, q = [100 * fractions.loc[d.high == i, k] for i in [True, False]]
    if p.var() + q.var() == 0:
        continue
    t = st.ttest_ind(p, q, equal_var=False)
    ci = t.confidence_interval()
    r.append(
        dict(
            population=k,
            n_high=len(p),
            n_lower=len(q),
            high_pct=p.mean(),
            lower_pct=q.mean(),
            delta_pp=p.mean() - q.mean(),
            lo=ci.low,
            hi=ci.high,
            p=t.pvalue,
        )
    )
res = pd.DataFrame(r)
res["q"] = st.false_discovery_control(res.p)
res.to_csv(W / "public/LowBloodIleum.tsv", sep="\t", index=False)
print(res.round(4).to_string(index=False))
