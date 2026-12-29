from pathlib import Path
import numpy as np,pandas as pd,statsmodels.api as sm,hashlib
from scipy import stats
D=Path(__file__).resolve().parent
R=D.parents[1];M=R/'assay_comparisons/metabolite'
data=pd.read_table(D.parent/'protein/metabolite_input.tsv')
spec=pd.read_table(M/'modelsamples.tsv.gz')
groups=pd.read_table(D/'groups.tsv').set_index('group').metabolites.to_dict()
matrix={};records=[]
files=pd.read_table(R/'assay_comparisons/protein/files.tsv')
co=files[files.name=='AN002681.mwTab.txt'].iloc[0]
aux={}
for row in Path(co.path).read_text().splitlines():
 if row.startswith('SUBJECT_SAMPLE_FACTORS'):
  a=row.split('\t')
  cov=dict(s.split('=',1)for s in a[4].split('; ') if '=' in s)
  aux[hashlib.sha256((co.project+'|'+a[2]).encode()).hexdigest()[:16]]=[{'M':1,'F':0}.get(cov.get('Gender')),{'current smoker':1,'former smoker':0}.get(cov.get('Smoking Status'))]
for condition,v in data.groupby('condition'):
 assert v.matched_label.is_unique
 for group,labels in groups.items():
  labels=labels.split()
  if not set(labels)<=set(v.matched_label):continue
  arms=[];values=[]
  for lab in labels:
   record=v[v.matched_label==lab].iloc[0]
   fid=record.feature_key.split('_')[0]
   if fid not in matrix:
    f=np.load(M/'input'/(fid+'.npz'))
    matrix[fid]=pd.DataFrame(f['values'],columns=f['sample_keys'],index=f['feature_keys'])
   arm=spec[spec.contrast==record.contrast].set_index('sample_key').is_case.sort_index()
   assert arm.index.is_unique
   arms.append(arm)
   values.append(matrix[fid].loc[record.feature_key,arm.index])
  if not all(a.equals(arms[0]) for a in arms):print('no matched panels',condition,group);continue
  x=pd.concat(values,axis=1)
  assert np.isfinite(x).all().all() and (x>0).all().all()
  x=np.log2(x)
  z=((x-x.mean())/x.std()).mean(axis=1)
  cov=arm.to_frame()
  if condition=='COPD':
   cov[['male','smoking']]=[aux[i] for i in arm.index]
  fit=sm.OLS(z,sm.add_constant(cov)).fit(cov_type='HC3',use_t=True)
  records.append([v.study.iloc[0],condition,v.tissue.iloc[0],group,int(arm.sum()),len(arm)-int(arm.sum()),fit.params.is_case,*fit.conf_int().loc['is_case'],fit.pvalues.is_case])
r=pd.DataFrame(records,columns='study disease material group case_n control_n effect lo hi p'.split())
r['q']=stats.false_discovery_control(r.p)
r.to_csv(D/'circulation.tsv',sep='\t',index=False)
print(len(r),r[r.q<.05].to_string(index=False))
# Directional partial conjunction in at least two study sources.
ra=[]
for group,g in r.groupby('group'):
 def pc(s):
  pv=np.where(g.effect*s>0,g.p/2,1-g.p/2)
  return min(1,max(pv[g.study!=k].min()*sum(g.study!=k) for k in g.study.unique()))
 u,v=pc(1),pc(-1)
 ra.append([group,len(g),g.study.nunique(),u,v,min(1,2*min(u,v))])
q=pd.DataFrame(ra,columns='group contrasts studies p_up p_down p'.split())
q['q']=stats.false_discovery_control(q.p)
print(q.to_string(index=False))
q.to_csv(D/'replication.tsv',sep='\t',index=False)
