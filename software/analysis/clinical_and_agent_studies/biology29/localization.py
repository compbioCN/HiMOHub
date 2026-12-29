"""Post hoc: evaluate disjoint lineage marker proxies and gene-level sources."""
from base import *
from regions import prep, wls
extra={'Phagocytes':'TYROBP FCER1G CSF1R AIF1 LST1'.split(),'Tcells':'CD3D CD3E CD2'.split(),'Stroma':'DCN LUM COL1A1 COL3A1'.split(),'Epithelium':'KRT8 KRT18 KRT19 EPCAM'.split()}
assert len(set(genes+sum(extra.values(),[])))==73
def mark():
 t,m,x,y,b=pd.read_pickle(P/'clinical.pkl')
 _,X,_,Y,_=pd.read_pickle(V/'clinical28/private/inputs.pkl')
 coefs=[];indiv=[]
 ref=m.groupby('pid').nancy.transform('count').eq(0)
 for mask in [False,True]:
  u,s,_=prep(mask)
  for name,d,l,q,r in [('IBDome',u,X,x,x.index),('MSCCR',s,Y,y,y.loc[ref].index)]:
   def norm(a):return (a-a.loc[r].mean())/a.loc[r].std(ddof=0)
   h=norm(pd.DataFrame({k:norm(l[v]).mean(1) for k,v in extra.items()}))
   f=d.join(h).join(norm(q[genes]))
   assert not f.isna().any().any()
   unit=f.groupby(['pid','visit_key','site','dx'],as_index=False).mean(numeric_only=True)
   a=unit[unit.groupby('visit_key').site.transform('size')>1].copy()
   model=list(G)+list(extra)
   for k,values in zip(model,wls(a,'injury',model)):
    coefs.append(dict(study=name,mask='Omit S100 genes' if mask else 'Full',program=k,people=a.pid.nunique(),**dict(zip(['estimate','lo','hi','p'],values))))
   if not mask:
    for k in G:
     for g in G[k]:
      vals=wls(a,g,['injury'])[0]
      indiv.append(dict(study=name,program=k,gene=g,people=a.pid.nunique(),**dict(zip(['estimate','lo','hi','p'],vals))))
 print(release(bh(pd.DataFrame(coefs)),'composition').query("program=='S100' or program=='IFN'").to_string(index=False))
 u=release(bh(pd.DataFrame(indiv)),'histogenes')
 print(u[(u.q<.05)&(u.estimate>0)].groupby(['program','gene']).size().loc[lambda z:z==2])
def genesources():
 x,Z,allgenes=pd.read_pickle(M/'private/data.pkl');s=out('shares').query("analysis=='Full'").set_index('source')
 a=Z[:,[allgenes.index(g) for g in genes]]
 L=[]
 for source,method,uid,vals,keep in pd.read_pickle(P/'shares.pkl'):
  if method!='Full':continue
  I=s.loc[source]
  h=[x[x.lineage.eq(l)].reset_index().set_index('uid').loc[uid,'index'].values for l in ['T','MonoMac',I.partner]]
  for j,g in enumerate(genes):
   v=a[np.stack(h,axis=1),j]
   v=v[np.isfinite(v).all(1)]
   if len(v)<8:continue
   L.append(dict(source=source,fold=I.fold,tissue=I.tissue,partner=I.partner,program='IFN' if g in G['IFN'] else 'S100',gene=g,people=len(v),T=v[:,0].mean(),MonoMac=v[:,1].mean(),other=v[:,2].mean(),contrast=(v[:,1]-v[:,0]).mean()))
 s=release(L,'gene_sources')
 estimates=[dict(fold=k[0],program=k[1],gene=k[2],sources=len(v),people=v.people.sum(),T=v['T'].mean(),MonoMac=v.MonoMac.mean(),other=v.other.mean(),**avg(v.contrast)) for k,v in s.groupby(['fold','program','gene'])]
 y=release(bh(pd.DataFrame(estimates)),'genesummary')
 print(y.groupby(['fold','program']).agg({'estimate':['min','max','mean'],'sources':'min'}))
 print(y[(y.estimate>0)&(y.q<.05)].groupby(['fold','program']).size())
if __name__=='__main__': mark();genesources()
