"""Reconstitute all peak calls without the old single-gene prevalence filter."""
from shared import *
import sys, os, multiprocessing as mp
sys.path.insert(0,str(ext.resolve()))
import peaks
peaks.refs={}
for build in [19,38]:
 r=read(ext/f'tables/reference{build}.tsv').sort_values(['chr','tss'],kind='stable').reset_index(drop=True)
 peaks.refs[build]=(r.to_dict('records'),{c:(a.index.to_numpy(),a.tss.to_numpy()) for c,a in r.groupby('chr')})
for p,build in [('112654',19),('282992',38)]:
 files=peaks.files(p)
 with mp.get_context('fork').Pool(3) as pool: vals=list(pool.map(peaks.signals,files))
 x=pd.DataFrame([v[0] for v in vals],index=[f['name'].split('_')[0] for f in files],columns=[g['symbol'] for g in peaks.refs[build][0]])
 for j in (ext/'input').glob('ATAC_'+p+'_*'):
  v=x.loc[read(j/'design.tsv')['sample'],read(j/'features.tsv').symbol]
  np.testing.assert_array_equal((v>0)*100,read(j/'matrix.tsv.gz',header=None).T.values)
 x.index.name='sample'
 x.to_csv(f'calls_{p}.tsv.gz',sep='\t')
