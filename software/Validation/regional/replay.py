"""Verify the regional rankings and tests using anonymous score histograms."""
from pathlib import Path
import pandas as pd,numpy as np
from scipy import stats
d=Path(__file__).resolve().parent
keys='study subset first second score'.split()
t=pd.read_table(d/'regional.tsv').set_index(keys)
g=pd.read_table(d/'histograms.tsv').groupby(keys)
assert len(g)==len(t)
for ix,r in t.iterrows():
 h=g.get_group(ix)
 x=np.repeat(h.value.values,h.frequency.values)
 assert len(x)==r.people
 np.testing.assert_allclose([x.mean(),stats.ttest_1samp(x,r.null).pvalue],[r.concordance,r.p],atol=1e-9)
np.testing.assert_allclose(stats.false_discovery_control(t.p),t.q,atol=1e-9)
print('Verified means, tests and multiple testing correction for',len(t),'summaries.')
