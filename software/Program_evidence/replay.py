"""Rebuild Figures 3 and 7 and Supplementary Figure 34 from the included workbooks and verify the main numerical results."""
from pathlib import Path
import sys,os,subprocess
import itertools
import pandas as pd,numpy as np
from scipy import stats
W=Path(__file__).resolve().parent
os.chdir(W)
(W/'audit').mkdir(exist_ok=True)
(W/'release').mkdir(exist_ok=True)
def tab(x):return pd.read_table(x+'.tsv')
def bh(x):
 s=x[x.p.notna()]
 assert np.allclose(stats.false_discovery_control(s.p),s.q,rtol=2e-6,atol=1e-13)
 return len(s)
r=tab('donor/summary')
assert bh(r)==4595
r=r[(r.subset=='All') & r.q.notna()]
assert len(r)==1086 and r.program.nunique()==85
sig=r[r.q<.05]
assert len(sig)==33 and sig.program.nunique()==16 and (sig['mean']>0).all()
v=tab('donor/source_weights')
d=tab('donor/matched_effects');assert bh(d)==30
t=tab('donor/matched_contrasts')
for k,sel in [('All',t),('Added',t[t.added==1]),('Additional donor comparisons outside the discovery and tissue analyses',t[(t.added==1)&~t.discov_prior&~t.pooled_prior])]:
 src=sel.groupby(['source_id','id'])[list(d.endpoint.unique())].mean().groupby('source_id').mean()
 for row in d[d.subset==k].itertuples():
  est=src[row.endpoint]
  assert np.isclose(est.mean(),row.mean) and np.allclose(stats.t.interval(.95,len(est)-1,loc=est.mean(),scale=stats.sem(est)),[row.lo,row.hi])
  assert np.isclose(stats.ttest_1samp(est,0).pvalue,row.p,rtol=2e-5,atol=1e-17)
for k,g in v[v.subset.isin(('All','Added'))].groupby('subset'):
 s=g.S100_overall-g.IFN_overall
 m=d[(d.subset==k)&(d.endpoint=='average_gap')].iloc[0]
 assert (g.gap_case>0).all() and (g.gap_ref>0).all()
 assert np.isclose(s.mean(),m['mean']) and (s>0).sum()==m.sources
 assert np.isclose(stats.ttest_1samp(s,0).statistic,s.mean()/stats.sem(s))
 assert np.allclose(stats.t.interval(.95,len(s)-1,loc=s.mean(),scale=stats.sem(s)),[m.lo,m.hi])
assert bh(tab('donor/crosscheck'))==6
a=tab('methyl/final_programs')
assert bh(a)==4505 and (a.q<.05).sum()==424
assert a.gse.nunique()==64 and a.contrast.nunique()==95 and a[a.q.notna()].program.nunique()==53
assert bh(tab('methyl/final_ifn_vs_s100'))==93
b=tab('methyl/matched_interactions')
assert bh(b)==510 and (b.q<.05).sum()==0
c=tab('spatial/allocation');assert bh(c)==9
u=tab('spatial/allocation_specimens')
for row in c.itertuples():
 x=u[(u.test==row.test)&(u.project==row.project)].groupby('record').log2odds.mean().to_numpy()
 assert len(x)==row.n and np.isclose(2**x.mean(),row.odds_ratio)
 mat=np.array(list(itertools.product((-1,1),repeat=len(x))))
 assert np.isclose((np.abs((mat*x).mean(axis=1))>=abs(x.mean())-1e-12).mean(),row.p)
assert tab('spatial/linkage').used.sum()==847698
for f in ['paired_skin.py','fields/check_maps.py','draw49.py']:subprocess.run([sys.executable,f],check=True)
print('Verified source means, global corrections, paired skin contrasts and spatial odds ratios. Rebuilt Fig3, Fig7 and SupFig34 in Figures.')
