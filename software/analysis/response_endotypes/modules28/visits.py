"""Separate baseline and post-treatment activity where the original donor stratum combined visits."""
from subtests import *
from scipy import sparse as sp
import json
base=R/'cellular_landscape/perstudy';step=R/'reference_atlas'
ref=np.load(M/'analysis_rows.npy',mmap_mode='r');units=read(base/'units.tsv')
u=units[units.project.eq('GEO/GSE296117')]
assert len(u)==1 and len(ref)==23031807
I=u.iloc[0];cell=np.load(base/'data'/str(I.id)/'cell.npz')
ix=ref[I.a:I.b]
np.testing.assert_array_equal(ix,cell['row'])
labels=np.array(json.loads((base/'categories.json').read_text())['cluster'])[cell['cluster']]
unit=step/'core/units'/I.unit
mask=np.load(unit/'final.npy')[ix-I.start];X=sp.load_npz(step/I.matrix).tocsr()[mask]
a=read((step/I.matrix).with_name('obs.tsv.gz')).iloc[mask].reset_index(drop=True)
a['cluster']=labels;a['lineage']=a.cluster.str.split('.').str[0]
mapped=np.load(unit/'genes.npy');Gid=pd.Index((base/'genes.txt').read_text().splitlines()).get_indexer(genes)
ids=pd.Index(Gid).get_indexer(mapped);ok=np.flatnonzero(ids>=0)
Mtx=X[:,ok]@sp.csr_matrix((np.ones(len(ok)),(np.arange(len(ok)),ids[ok])),shape=(len(ok),len(Gid)))
depth=X[:,mapped>=0].sum(1).A1
old=x[x.source.eq('GSE296117')].copy()
assert np.all(depth>0) and set(a.donor)==set(old.donor)
cv=np.load(base/'cover.npy',mmap_mode='r')[I.name,Gid]
def reget(Q,phase,L):
 u=Q.copy().reset_index(drop=True);zs=[]
 for j,row in u.iterrows():
  select=a.donor.eq(row.donor)
  if phase!='both':select&=a.phase.eq(phase)
  u.loc[j,'total']=select.sum()
  select&=a[L].eq(row[L])
  z=np.flatnonzero(select);u.loc[j,'n']=len(z);u.loc[j,'mapped']=depth[z].sum()
  mat=np.log2(1+Mtx[z].sum(0).A1*1e6/max(u.loc[j,'mapped'],1));mat[~cv]=np.nan
  zs.append(mat)
 return u,np.stack(zs)
qb=q[q.source.eq('GSE296117')]
gidx=[genes.index(a) for a in g]
out=[];tr=[]
for phase in ['both','baseline','post']:
 for scope,Xr,key in [('Subtype',qb,'cluster'),('Lineage',old,'lineage')]:
  w,s=reget(Xr,phase,key)
  if phase=='both':
   np.testing.assert_array_equal(w.n,Xr.n);np.testing.assert_array_equal(w.mapped,Xr.mapped)
   if key=='cluster':np.testing.assert_allclose(s[:,gidx],v[Xr.index])
   else:np.testing.assert_allclose(s,Z[Xr.index])
  Y1,C1=compute2(w,s,genes)
  if scope=='Lineage':
   sets=[('T','MonoMac','IFN'),('T','MonoMac','Early TF')]
   tri=[w[w.lineage.eq(tag)&w.n.ge(10)&w.mapped.ge(5000)].reset_index().set_index('donor') for tag in ['T','MonoMac','NK']]
   align=sorted(set.intersection(*[set(y.index) for y in tri]))
   for k in ['PF001','PF004']:
    zz=[]
    for y in tri:
     dd=y.loc[align];ss=s[dd['index'].values]
     scores=np.stack([np.nanmean(ss[:,[genes.index(z) for z in G[k][h::3]]],axis=1) for h in range(3)],axis=1)
     rr,yes=resid(scores,cov(dd))
     if yes.all():zz.append(rr[:,None,:])
    if len(zz)==3:
     rr=np.mean([cross(zz[i],zz[j]) for i,j in [(0,1),(0,2),(1,2)]])
     tr.append(dict(phase=phase,program=c.loc[k,'short'],n=len(align),r=rr))
  else:sets=[('T.09','MonoMac.01','IFN'),('T.04','MonoMac.01','Early TF'),('T.09','MonoMac.04','Early TF')]
  for i,j,arm in sets:
   sub=w[w.n.ge(10)&w.mapped.ge(5000)].reset_index()
   pair=sub[sub[key]==i].merge(sub[sub[key]==j],on='uid')
   vals=list(estimate([pair.index_x.values,pair.index_y.values],Y1,C1,w))
   val=next((z for x1,x2,z in vals if x1==x2==arm),np.nan)
   out.append(dict(phase=phase,scope=scope,T_id=i,MonoMac_id=j,arm=arm,n=len(pair),r=val))
print(pd.DataFrame(out));print(pd.DataFrame(tr))
save(pd.DataFrame(out),'visit_pairs');save(pd.DataFrame(tr),'visit_triads')
