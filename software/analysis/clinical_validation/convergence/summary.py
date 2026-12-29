from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats as st

D = Path(__file__).resolve().parent
W = D.parent
O = D / "public"
t = pd.read_table(O / "Bulk_pairs.tsv", dtype={"disease": str})
s = (
    pd.read_table(W / "therapy/public/contrast.tsv")
    .query('cohort=="PsO" and mode=="Markers" and time==12 and effect=="Difference"')
    .copy()
)
s["outcome"] = s.target.replace({"Effector": "Tcell", "S100clean": "S100"})
s["disease"] = "Psoriasis"
y = pd.read_table(W / "clinical/public/Pairs_in_tissue.tsv").query(
    'term=="NeutrophilPair - IFNpair" and outcome in ["Tcell","Early","S100"]'
)
j = pd.concat([y, s])[["disease", "outcome", "n", "beta", "lo", "hi", "p", "q"]]
j.to_csv(O / "Tissue_differences.tsv", index=False, sep="\t")
L = []
for name, g in j.groupby("outcome"):
    z = g.beta
    L.append(dict(program=name, settings=len(g), p=g.p.max() if (z.min() * z.max() > 0) else 1.0))
d = pd.DataFrame(L)
d["q"] = st.false_discovery_control(d.p)
print(d)
d.to_csv(O / "Cross_setting.tsv", index=False, sep="\t")
M = t.pivot(index="block", columns="outcome", values="delta")
r = []
for i, z in {
    "Early vs cytotoxicity": M.Early - M.Tcell,
    "S100 vs cytotoxicity": M.S100 - M.Tcell,
    "Early vs S100": M.Early - M.S100,
}.items():
    a = st.ttest_1samp(z, 0)
    lo, hi = a.confidence_interval()
    r.append(dict(comparison=i, n=len(z), mean=z.mean(), lo=lo, hi=hi, p=a.pvalue))
d = pd.DataFrame(r)
d["q"] = st.false_discovery_control(d.p)
print(d)
d.to_csv(O / "Program_contrasts.tsv", index=False, sep="\t")
t17 = pd.read_table(W.parent / "paired_tissues/bridge/public/Bulk_associations.tsv")
print("overlap", len(set(t.block) & set(t17.block)))
