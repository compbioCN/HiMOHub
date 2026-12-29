"""Lineage allocation and within-program coordination are distinct properties."""
from base import *
from itertools import combinations
def make():
 release([dict(program=k,gene=g,rank=j+1,arm=j%3+1) for k,gg in G.items() for j,g in enumerate(gg)],'genes')
 x,Z,allgenes=pd.read_pickle(M/'private/data.pkl')
 pairs=pd.read_pickle(M/'private/pairs.pkl')
 roster=read(M/'public/Module28_roster.tsv')
 roster=roster[roster.fold!='Set aside']
 assert not roster.block.duplicated().any() and len(roster)==44
 a=Z[:,[allgenes.index(g) for g in genes]]
 depth=x.mapped.values.astype(int)
 raw=(np.exp2(np.nan_to_num(a))-1)*depth[:,None]/1e6
 np.testing.assert_allclose(raw,np.rint(raw),atol=.0001)
 # Rarefy the 57 genes jointly with all other genes as a final category.
 rng=np.random.default_rng(29091)
 draws=50
 logs=np.zeros_like(a)
 for k in range(draws):
  den=depth.copy();left=np.full(len(a),5000)
  for j,m in enumerate(np.rint(raw).astype(int).T):
   sampled=rng.hypergeometric(m,den-m,left)
   logs[:,j]+=np.log2(1+200*sampled)
   den-=m;left-=sampled
 logs/=draws;logs[np.isnan(a)]=np.nan
 rows=[];priv=[];geo=[]
 for I in roster.itertuples():
  d=pairs[pairs.project.eq(I.project)&pairs.tissue.eq(I.tissue)&pairs[I.partner].gt(0)].copy()
  assert len(d)==I.n and not d.donor.duplicated().any() and d.block.nunique()==1
  h=[x[x.lineage.eq(l)].reset_index().set_index('uid').loc[d.uid,'index'].values for l in ['T','MonoMac',I.partner]]
  hs=np.stack(h,axis=1)
  assert x.n.values[hs].sum()==I.profiles
  key=dict(fold=I.fold,source=I.source,block=I.block,project=I.project,tissue=I.tissue,partner=I.partner,kind=I.kind,profiles=I.profiles,n=I.n)
  geo.append(dict(**key,dx='|'.join(sorted(set(d.diagnosis_code)-{''}))))
  for analysis in ['Full','Omit S100 genes','Depth 5000']:
   vals={};cov={}
   for k,gs in G.items():
    ix=[genes.index(z) for z in gs if analysis!='Omit S100 genes' or not z.startswith('S100')]
    y=(logs if analysis=='Depth 5000' else a)[hs][:,:,ix]
    c=np.isfinite(y).sum(2);cov[k]=c.min()
    if not np.all(c>=.8*len(ix)):break
    y=np.nanmean(y,axis=2)
    ok=y.sum(1)>0
    y[~ok]=np.nan
    vals[k]=y/y.sum(1,keepdims=True)
   if len(vals)!=2:continue
   keep=np.isfinite(vals['S100'][:,0])&np.isfinite(vals['IFN'][:,0])
   res=dict(**key,analysis=analysis,people=keep.sum(),genes_IFN=cov['IFN'],genes_S100=cov['S100'])
   assert keep.sum()>=.75*I.n
   for k,y in vals.items():
    for j,k2 in enumerate(['T','MonoMac','partner']):
     res[k+'_'+k2]=y[keep,j].mean()
    res[k+'_breadth']=np.mean(1/(y[keep]**2).sum(1))
   res['MonoMac_difference']=res['S100_MonoMac']-res['IFN_MonoMac']
   res['breadth_difference']=res['IFN_breadth']-res['S100_breadth']
   rows.append(res)
   priv.append((I.source,analysis,d.uid,vals,keep))
  z=[];eligible=np.ones(2,dtype=bool)
  for ix in h:
   l=x.iloc[ix].copy()
   X=pd.get_dummies(l[['reference_class','diagnosis_code','treatment']],dtype=float,drop_first=True).values
   X=np.c_[np.ones(len(l)),X,np.log(l.n/l.total),np.log(l.mapped/l.n)]
   Y=[]
   for j,gs in enumerate(G.values()):
    for arm in range(3):
     idx=[genes.index(s) for s in gs[arm::3]]
     y=a[ix][:,idx];c=np.isfinite(y).sum(1)
     eligible[j]&=(c>=.8*len(idx)).all() and ((y>0).sum(1)/c).mean()>=.1
     r=st.rankdata(np.nanmean(y,axis=1))
     z0=r-X@(np.linalg.pinv(X)@r)
     v=np.linalg.norm(z0)
     eligible[j]&=v>1e-6
     Y.append(z0/max(v,1e-8))
   z.append(np.array(Y))
  geo[-1].update(eligible_IFN=eligible[0],eligible_S100=eligible[1])
  if not eligible.all():continue
  es=[]
  for (i,j),edge in zip(combinations(range(3),2),['T_MonoMac','T_partner','MonoMac_partner']):
   C=z[i]@z[j].T
   f=np.mean(C[:3,:3][~np.eye(3,dtype=bool)])
   s=np.mean(C[3:,3:][~np.eye(3,dtype=bool)])
   m=(C[3:,:3].mean()+C[:3,3:].mean())/2
   es.append([f,s,m])
   geo[-1].update({k+'_'+edge:v for k,v in zip(['IFN','S100','mixed'],es[-1])})
  f,s,m=np.mean(es,axis=0)
  geo[-1].update(IFN=f,S100=s,mixed=m,IFN_specificity=f-m,S100_specificity=s-m,IFN_minus_S100=f-s)
 pd.to_pickle(priv,P/'shares.pkl')
 r=release(rows,'shares');c=release(geo,'coordination')
 rr=[]
 for (fold,method),l in r.groupby(['fold','analysis']):
  for k in (['MonoMac_difference','breadth_difference'] if method=='Full' else ['MonoMac_difference']):
   rr.append(dict(fold=fold,analysis=method,contrast=k,sources=len(l),people=l.people.sum(),positive=(l[k]>0).sum(),**avg(l[k])))
 for fold,l in c.dropna(subset='mixed').groupby('fold'):
  for k in ['IFN','S100','mixed','IFN_specificity','S100_specificity','IFN_minus_S100']:
   rr.append(dict(fold=fold,analysis='Coordination',contrast=k,sources=len(l),people=l.n.sum(),positive=(l[k]>0).sum(),**avg(l[k])))
 u=pd.DataFrame(rr)
 u['q']=u.groupby('fold').p.transform(lambda s:st.false_discovery_control(s))
 print(release(u,'triplet').to_string(index=False))
 print(r[r.analysis=='Full'].groupby('fold').mean(numeric_only=True).T)
 print(c.groupby(['fold','eligible_IFN','eligible_S100']).size())
if __name__=='__main__':make()
