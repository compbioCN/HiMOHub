"""Donor-matched views from the high-confidence atlas reference. Run from repository root."""
from pathlib import Path
import sys,itertools
import pandas as pd,numpy as np
from scipy import stats as st
D=Path(__file__).resolve().parent
R=D.parents[1];O=D/'public';P=D/'private';O.mkdir(exist_ok=True);P.mkdir(exist_ok=True)
F=R/'response_endotypes';B=F/'endotypes28';M=F/'modules28'
sys.path.insert(0,str(M))
import screen as sc
def save(t,n):
 t.to_csv(O/(n+'.tsv'),sep='\t',index=False,float_format='%.10g')
 return t
def bh(t):
 ix=np.isfinite(t);a=np.full(len(t),np.nan)
 if ix.any():a[ix]=st.false_discovery_control(t.loc[ix].to_numpy())
 return a
def infer(v):
 v=np.array(v);v=v[np.isfinite(v)]
 if len(v)<4:return [len(v),np.mean(v) if len(v) else np.nan,*[np.nan]*3]
 x=st.ttest_1samp(v,0.)
 return len(v),v.mean(),*x.confidence_interval(),x.pvalue
catalog=pd.read_table(M/'public/Module28_atlas.tsv').set_index('signature')
names=catalog.program.to_dict()
tree=pd.read_table(B/'public/Gradient28_tree.tsv').set_index('signature')
geneSets={k:[a for a in z.genes.split('|') if a not in sc.masks] for k,z in tree.iterrows() if k in sc.G and z.exclusive>=6}
geneSets={k:v for k,v in geneSets.items() if len(v)>=6}
assert len(set(sum(geneSets.values(),[])))==sum(map(len,geneSets.values()))
roster=pd.read_table(M/'public/Module28_roster.tsv').query("fold!='Set aside'").copy()
assert roster.block.is_unique and list(roster.groupby('fold').n.sum())==[1200,136]
def build():
 rows=np.load(R/'reference_atlas/release/analysis_rows.npy',mmap_mode='r')
 assert len(rows)==23031807 and np.array_equal(rows,np.load(R/'program_discovery/discovery/population/archive_row.npy',mmap_mode='r'))
 assert pd.read_table(R/'program_families/atlas/foundation/strata_clinical.tsv.gz',usecols=['n']).n.sum()==len(rows)
 G=list(geneSets)
 A=np.zeros((len(sc.genes),len(G)*2))
 for j,k in enumerate(G):
  for i,a in enumerate(geneSets[k]):A[sc.genes.index(a),2*j+i%2]=1
 V=np.isfinite(sc.Z)@A; Y=np.nan_to_num(sc.Z)@A/np.maximum(V,1)
 C=(sc.Z>0)@A/np.maximum(V,1)
 scores={};log=[];meta=[]
 for u in roster.itertuples():
  t,ix=sc.get(u)
  assert sum(y.n.sum() for y in t)==u.profiles
  q=t[0]
  meta.append([u.block,u.project,u.tissue,u.partner,u.fold,u.n,u.profiles,sum(q.reference_class=='case'),sum(q.reference_class=='control'),'|'.join(sorted(set(q.diagnosis_code)-{''}))])
  for design in ['All','Cases','Controls']:
   use=np.ones(len(q),dtype=bool) if design=='All' else (q.reference_class==('case' if design=='Cases' else 'control')).values
   if use.sum()<8:continue
   res=[];valid=[]
   for item,idx in zip(t,ix):
    k=sc.cov(item.loc[use]);idx=idx[use]
    if len(k)-np.linalg.matrix_rank(k)<3:break
    Z,ok=sc.resid(Y[idx],k)
    ok&=(V[idx]>=.8*A.sum(0)).all(0)&(C[idx].mean(0)>=.1)
    res.append(Z.reshape(len(idx),len(G),2));valid.append(ok.reshape(-1,2).all(1))
   if len(res)!=3:continue
   a=np.stack(res);ok=np.stack(valid)
   scores[(u.block,design)]=(a,ok)
   if design=='All':
    for j,g in enumerate(G):log.append([u.block,u.fold,g,names[g],*ok[:,j],ok[:2,j].all(),ok[:,j].all()])
 obs=save(pd.DataFrame(log,columns='block split signature program T myeloid partner pair triad'.split()),'measurement')
 save(pd.DataFrame(meta,columns='block project tissue partner split donors profiles cases controls diagnoses'.split()),'sources')
 train=obs[obs.split.eq('Discovery')].groupby('signature').pair.mean()
 f=sorted(train[train>=.8].index);print('candidates',len(G),'genes',sum(map(len,geneSets.values())),len(f),'retained')
 a=catalog[['program','representatives']].copy();a['eligible_fraction']=train;a['use']=a.index.isin(f)
 a['A']=['|'.join(geneSets.get(k,[])[::2])for k in a.index];a['B']=['|'.join(geneSets.get(k,[])[1::2])for k in a.index]
 save(a.reset_index(),'panel')
 print(a[a.use][['program','eligible_fraction']].round(2))
 pd.to_pickle((G,f,scores),P/'views.pkl')
if __name__=='__main__':build()
