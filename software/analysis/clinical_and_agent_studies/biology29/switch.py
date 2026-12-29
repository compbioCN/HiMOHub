"""Post hoc marker bridge from single cells to regional histology."""
from base import *
from regions import prep,wls
from localization import extra
def switch():
 x,Z,ag=pd.read_pickle(M/'private/data.pkl')
 a=Z[:,[ag.index(g) for g in genes]]
 pairs=pd.read_pickle(M/'private/pairs.pkl')
 e=read(M/'public/Module28_eligible.tsv');e=e[e.partner=='Epithelial'].drop_duplicates('block')
 z=[]
 for I in e.itertuples():
  if I.tissue in ['ileum','intestine','duodenum','mucosa of sigmoid colon','ileal mucosa','descending colon','colon']:group='Intestine'
  elif I.tissue in ['lung','lung parenchyma','bronchus']:group='Airway or lung'
  elif I.tissue=='skin':group='Skin'
  else:continue
  d=pairs[pairs.project.eq(I.project)&pairs.tissue.eq(I.tissue)&pairs[I.partner].gt(0)].copy()
  assert len(d)==I.n and not d.donor.duplicated().any() and d.block.nunique()==1
  h=np.stack([x[x.lineage.eq(l)].reset_index().set_index('uid').loc[d.uid,'index'].values for l in ['T','MonoMac','Epithelial']],axis=1)
  depth=x.mapped.values[h]
  for j,g in enumerate(genes):
   v=a[h,j];keep=np.isfinite(v).all(1)
   if keep.sum()<8:continue
   r=v[keep,:];u=np.rint((np.exp2(r)-1)*depth[keep,:]/1e6)
   u=u[u.sum(1)>0];p=np.array([np.nan]*3) if len(u)<5 else (u/u.sum(1,keepdims=True)).mean(0)
   z.append(dict(group=group,source=I.source,block=I.block,project=I.project,site=I.tissue,n=len(r),expressing=len(u),program='IFN' if g in G['IFN'] else 'S100',gene=g,T=r[:,0].mean(),MonoMac=r[:,1].mean(),Epithelial=r[:,2].mean(),diff=(r[:,2]-r[:,1]).mean(),Tshare=p[0],MonoMacshare=p[1],Epithelialshare=p[2]))
 q=release(z,'epithelial')
 w=[]
 for gene,d in q.groupby('gene'):
  l=d[d.group=='Intestine'];o=d[d.group!='Intestine']
  assert len(l)>=4 and len(o)>=4
  t=st.ttest_ind(l['diff'],o['diff'],equal_var=False)
  w.append(dict(gene=gene,program=d.program.iloc[0],intestinal_sources=len(l),comparators=len(o),intestinal=l['diff'].mean(),respiratory_skin=o['diff'].mean(),estimate=l['diff'].mean()-o['diff'].mean(),lo=t.confidence_interval().low,hi=t.confidence_interval().high,p=t.pvalue))
 u=release(bh(pd.DataFrame(w)),'contrast')
 print(u.sort_values('p').head(10).to_string(index=False))
 print(q.query("gene=='LGALS2'").groupby('group')[['T','MonoMac','Epithelial','Tshare','MonoMacshare','Epithelialshare','n']].mean())
 print(q.query("gene=='LGALS2'")[['source','n','group','Epithelial','MonoMac','Epithelialshare']].to_string(index=False))
def adjust():
 t,m,x,y,b=pd.read_pickle(P/'clinical.pkl')
 _,X,_,Y,_=pd.read_pickle(V/'clinical28/private/inputs.pkl')
 u,s,_=prep()
 ref=m.groupby('pid').nancy.transform('count').eq(0)
 w=[]
 for name,d,l,q,r in [('IBDome',u,X,x,x.index),('MSCCR',s,Y,y,y.loc[ref].index)]:
  def norm(a):return (a-a.loc[r].mean())/a.loc[r].std(ddof=0)
  h=norm(pd.DataFrame({k:norm(l[v]).mean(1) for k,v in extra.items()}))
  f=d.join(h).join(norm(q[genes]))
  unit=f.groupby(['pid','visit_key','site','dx'],as_index=False).mean(numeric_only=True)
  a=unit[unit.groupby('visit_key').site.transform('size')>1].copy()
  for g in genes:
   vals=wls(a,g,['injury']+list(extra))[0]
   w.append(dict(study=name,gene=g,people=a.pid.nunique(),**dict(zip(['estimate','lo','hi','p'],vals))))
 print(release(bh(pd.DataFrame(w)),'adjusted').query("gene=='LGALS2' or gene=='S100A8'").to_string(index=False))
if __name__=='__main__':switch();adjust()
