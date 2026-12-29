"""Recalculate all scientific panels from the aggregate source workbook.

Run python verify.py [path/to/EDFig4.xlsx]. Libraries: pandas, openpyxl, NumPy and SciPy.
Only aggregated source-level scores and sample labels are read.
"""
from pathlib import Path
import sys
import numpy as np,pandas as pd
from scipy import stats

if not __debug__:
    raise SystemExit("Checks require assertions. Run without the -O option.")

src=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name('EDFig4.xlsx')
w=pd.ExcelFile(src)
def sheet(key):return w.parse(key,dtype=str,keep_default_na=False) if key=='B_labels' else w.parse(key)
def eq(x,y):
 np.testing.assert_allclose(x,y,rtol=1.e-7,atol=1.e-13,equal_nan=True)
def summary(x):
 x=np.asarray(x,dtype=float)
 m=x.mean();h=stats.t.ppf(.975,len(x)-1)*stats.sem(x)
 return [m,m-h,m+h]
s=sheet('AB_source_shares')
base=s[s.analysis.eq('All eligible')]
m=sheet('A_matrix').set_index('family')
eq(m.values,base.pivot(index='family',columns='source',values='M_share').loc[m.index,m.columns].values)
assert m.shape==(82,44)
assert m.iloc[:,:31].mean(1).is_monotonic_increasing
print('A:',m.notna().sum().sum(),'of',m.size,'source–program pairs')
labels=sheet('B_labels')
codes={r.block:set(r.registry_codes.split('|'))|(set(r.sample_diagnoses.split('|'))-{''}) for r in labels.itertuples()}
corr=sheet('B_correlations')
for r in corr.itertuples():
 v=s[s.analysis.eq(r.analysis)]
 fit=v[v.fold.eq('Discovery')&v.region.ne(r.region)]
 if r.exclusions!='Anatomy':fit=fit[fit.block.map(lambda x:codes[r.block].isdisjoint(codes[x]))]
 ref=fit.groupby('family').M_share.agg(['mean','size']).query('size >= 4')
 tmp=v[v.block.eq(r.block)].merge(ref,left_on='family',right_index=True)
 assert 8<=len(tmp)==r.programs
 eq(stats.spearmanr(tmp.M_share,tmp['mean']).statistic,r.rho)
tests=sheet('B_tests')
for r in tests.itertuples():
 v=corr[corr.analysis.eq(r.analysis)&corr.exclusions.eq(r.exclusions)].rho
 eq([v.median(),stats.binomtest((v>0).sum(),len(v),.5).pvalue],[r.median,r.p])
 if r.exclusions!='Anatomy':print('B:',r.analysis,'median rho',v.median())
eq(stats.false_discovery_control(tests.p),tests.q)
six=sheet('C_six')
for r in six.itertuples():
 a=base[base.fold.eq(r.fold)&base.family.eq(r.family)]
 assert a.n.sum()==r.donor_codes and len(a)==r.sources
 eq(summary(a.M_share),[r.mean,r.L,r.H])
print('C:',six.groupby('fold').family.agg(list).to_dict())
x=sheet('D_sources')
dt=sheet('D_tests')
for k,v in x.groupby('fold'):
 z=dt[dt.fold.eq(k)]
 eq(stats.false_discovery_control(z.p),z.q)
 r=z[z.analysis.eq('Full')&z.contrast.eq('MonoMac_difference')].iloc[0]
 eq(summary(v.S100-v.IFN),[r.estimate,r.lo,r.hi])
 eq(stats.ttest_rel(v.S100,v.IFN).pvalue,r.p)
 print('D:',k,100*r.estimate,'pp, P',r.p)
x=sheet('E_groups').pivot(index='source',columns='reference_class',values='triplet').dropna()
z=sheet('E_tests')
r=z[z.stratum.eq('Case minus control')&z.contrast.eq('triplet')].iloc[0]
eq(summary(x['case']-x.control),[r.mean_pp,r.L,r.H])
eq(stats.ttest_rel(x['case'],x.control).pvalue,r.P)
z=z.dropna(subset=["P"]);assert len(z)==34
eq(stats.false_discovery_control(z.P),z.q)
print('E:',len(x),'sources,',r.mean_pp,'pp, P',r.P)
