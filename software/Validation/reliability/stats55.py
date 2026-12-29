"""Run from aggregate correlation tables in this directory. Python 3, numpy, scipy, pandas."""
from pathlib import Path
from itertools import product
import pandas as pd,numpy as np
from scipy import stats
D=Path(__file__).resolve().parent
def save(df,name):
 df.to_csv(D/(name+'.tsv'),sep='\t',index=False,float_format='%.10g')
def bh(v,tot):
 return stats.false_discovery_control(np.r_[np.nan_to_num(v,nan=1),np.ones(tot-len(v))])[:len(v)]
def orig():
 df=pd.read_table(D/'covariance.tsv.gz')
 meta=df[['source','block','split','tissue','n']].drop_duplicates().sort_values(['split','source'])
 assert meta.source.is_unique and meta.block.is_unique and list(meta.groupby('split').n.sum())==[1200,136]
 pairs=df[['first','second']].drop_duplicates().sort_values(['first','second'])
 assert len(pairs)==54
 ids=pd.MultiIndex.from_frame(pairs)
 base=pd.MultiIndex.from_tuples([(k,*p,l,m) for k in meta.block for p in ids for l,m in [(0,1),(0,2),(1,2)]])
 x=df.set_index(['block','first','second','l','m']).reindex(base)[['iL','bL','iM','bM','intensity','bias']].to_numpy().reshape(len(meta),54,3,3,2)
 assert np.all(np.isnan(x)==np.isnan(x[:,:,:1,:1,:1]))
 return meta.reset_index(drop=True),pairs.reset_index(drop=True),x[:31],x[31:]
def match(w):
 # ... x pair x edge x role x metric
 a=np.sqrt(np.maximum(w,0).prod(axis=-2))
 return np.divide(a.min(axis=-1,keepdims=True),a,out=np.zeros_like(a),where=a>0)
def bystudy(x):
 return np.nanmean(x,axis=1)
def run():
 meta,pairs,h,t=orig()
 cal=np.nanmean(h[:,:,:,:2,:],axis=0)
 observed=t[:,:,:,2,:]
 rel=t[:,:,:,:2,:].mean(axis=3).mean(axis=2)
 raw=observed.mean(axis=2)
 precision=cal.mean(axis=(1,2))
 weights=match(cal)
 matched=(observed*weights).mean(axis=2)
 close=np.abs(np.diff(precision,axis=-1)[:,0])<=.10
 assert np.isfinite(raw).all(-1).sum(0).min()>=8
 a=pairs.copy()
 a['n_sources']=np.isfinite(raw[:,:,0]).sum(0)
 a['edges_positive']=(weights.min(-1)>0).sum(1)
 a['precision_within_0.1']=close
 for label,arr in [('training_agreement',precision),('test_agreement',np.nanmean(rel,0)),('raw',np.nanmean(raw,0)),('matched',np.nanmean(matched,0))]:
  for i,end in enumerate(['intensity','bias']):a[label+'_'+end]=arr[:,i]
 for name,x in [('raw',raw),('matched',matched)]:
  delta=x[:,:,0]-x[:,:,1]
  v=stats.ttest_1samp(delta,0,nan_policy='omit',axis=0)
  a[name+'_gap']=np.nanmean(delta,0);a[name+'_low'],a[name+'_high']=v.confidence_interval()
  a[name+'_p']=v.pvalue;a[name+'_q']=bh(v.pvalue,55)
 save(a,'all_pairs')
 print('Positive edges',a.edges_positive.value_counts().to_dict(),'close',sum(close),'pairs significant',sum(a.matched_q<.05))
 print(a.query('first=="IFN response" and second=="Vascular response"').T)
 s=meta.iloc[31:].copy()
 for k,ar in [('raw',raw),('matched',matched),('close',raw[:,close]),('agreement',rel)]:
  s[k+'_i'],s[k+'_b']=bystudy(ar).T;s[k+'_gap']=s[k+'_i']-s[k+'_b']
 save(s,'test_sources')
 # Bootstrap keeps all pairs and lineage edges together. Matched weights are estimated anew per resample.
 rng=np.random.default_rng(550146);B=19999
 out=[];means=[]
 def add(key,v,boot,positive,what):
  diff=v[0]-v[1];bb=boot[:,0]-boot[:,1]
  lo,hi=np.quantile(bb,[.025,.975])
  # Two-sided centered bootstrap tail probability for the null of a zero gap
  p=(1+(np.abs(bb-diff)>=abs(diff)).sum())/(len(bb)+1)
  out.append([key,what,len(t),positive,*v,diff,lo,hi,p])
 def resample(data):
  n=len(data);return rng.multinomial(n,np.ones(n)/n,size=B)/n
 tr=resample(h);te=resample(t)
 z=np.nan_to_num(h[:,:,:,:2,:]).reshape(len(h),-1)
 d=np.isfinite(h[:,:,:,:2,:]).reshape(len(h),-1).astype(float)
 cor=np.nan_to_num(observed)/(3*np.isfinite(observed[:,:,:,0]).all(-1).sum(1)[:,None,None,None])
 full=[]
 for start in range(0,B,500):
  b=tr[start:start+500]
  y=te[start:start+500]
  den=b@d
  assert den.min()>0
  cf=(b@z/den).reshape(len(b),54,3,2,2)
  numer=(y@cor.reshape(len(t),-1)).reshape(len(y),54,3,2)
  full.append((match(cf)*numer).sum((1,2)))
 for k,ar in [('Unadjusted',raw),('Reliability matched',matched),('Similar agreement',raw[:,close])]:
  m=bystudy(ar);assert np.isfinite(m).all()
  means.append(m)
  add(k,m.mean(0),np.concatenate(full) if k=='Reliability matched' else te@m,(m[:,0]>m[:,1]).sum(),ar.shape[1])
 m=bystudy(raw);den=bystudy(rel)
 add('Pooled attenuation correction',m.mean(0)/den.mean(0),(te@m)/(te@den),np.nan,54)
 if (D/'count_precision.tsv').exists():
  r=pd.read_table(D/'count_precision.tsv')
  g=r.groupby(['block','source','first','second'],as_index=False)[['corrected_i','corrected_b','count_i','count_b']].mean()
  j=g.groupby('block').mean(numeric_only=True).loc[s.block]
  assert len(g)==np.isfinite(raw[:,:,0]).sum()
  v=j[['corrected_i','corrected_b']].values
  means.append(v)
  s['count_i'],s['count_b']=v.T;s['count_gap']=v[:,0]-v[:,1]
  save(s,'test_sources')
  c=g.groupby(['first','second'])[['count_i','count_b','corrected_i','corrected_b']].mean()
  a=a.merge(c,on=['first','second'],validate='1:1')
  save(a,'all_pairs')
  add('Count noise correction',v.mean(0),te@v,(v[:,0]>v[:,1]).sum(),54)
  print('count precision',j[['count_i','count_b']].mean())
 q=pd.DataFrame(out,columns='analysis pairs sources positive intensity bias gap low high p'.split())
 q['q']=bh(q.p,5)
 ix=q.index[~q.analysis.str.startswith('Pooled')]
 signs=np.array(list(product([-1.,1.],repeat=len(t))))
 for i,mm in zip(ix,means):
  x=mm[:,0]-mm[:,1];assert abs(x.mean()-q.loc[i,'gap'])<1.e-7
  q.loc[i,'exact_p']=np.mean(np.abs(signs@x)>=abs(x.sum())-1.e-10)
  q.loc[i,'t_low'],q.loc[i,'t_high']=stats.ttest_1samp(x,0).confidence_interval()
 q.loc[ix,'exact_q']=bh(q.loc[ix,'exact_p'],len(ix))
 save(q,'overall')
 print(q.to_string(index=False))
 print('Mean test agreement',den.mean(0),'mean discovery agreement',precision.mean(0))
if __name__=='__main__':run()
