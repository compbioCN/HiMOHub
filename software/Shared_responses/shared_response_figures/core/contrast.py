"""All 55 comparisons of recurrent programs selected by bulk recurrence alone."""
from inputs import *
pan=list(catalog.index[catalog.tissue_q<.05])
assert len(pan)==11
core=[i for i in pan if catalog.loc[i,'coordination']=='Replicated']
def arms():
 q=[];sets={};over=[]
 for i,j in itertools.combinations(pan,2):
  shared=set(sc.G[i])&set(sc.G[j])
  gs=[[g for g in sc.G[k] if g not in shared] for k in [i,j]]
  over.append([i,j,names[i],names[j],'|'.join(sorted(shared)),*['|'.join(t)for t in gs],min(map(len,gs))>=4])
  if min(map(len,gs))<4:continue
  ii=[]
  for a in gs:
   for b in [0,1]:
    key=tuple(a[b::2]); ii.append(sets.setdefault(key,len(sets)))
  q.append([i,j,ii])
 save(pd.DataFrame(over,columns='first second label_1 label_2 removed kept_1 kept_2 eligible'.split()),'contrast_genes')
 A=np.zeros((len(sc.genes),len(sets)))
 for gs,h in sets.items():
  for g in gs:A[sc.genes.index(g),h]=1.
 V=np.isfinite(sc.Z)@A
 return q,(np.nan_to_num(sc.Z)@A/np.maximum(V,1)),((sc.Z>0)@A/np.maximum(V,1)),(V>=.8*A.sum(0))
def unit(z):
 length=np.linalg.norm(z,axis=1,keepdims=True)
 assert length.min()>1e-9
 return z/length
def dot(a,b):
 return np.array([(a[i]*b[j,: ,::-1]).sum(0).mean()for i,j in ((0,1),(0,2),(1,2))])
def run():
 q,Y,C,V=arms()
 rows=[];projections={}
 for u in roster.itertuples():
  t,ix=sc.get(u)
  Z=[];OK=[]
  for a,k in zip(t,ix):
   y,v=sc.resid(Y[k],sc.cov(a));Z.append(y)
   OK.append(v&V[k].all(0)&(C[k].mean(0)>=.1))
  Z=np.array(Z);ok=np.min(OK,axis=0)
  for i,j,ii in q:
   if not ok[ii].all():continue
   x=Z[:,:,ii[:2]];y=Z[:,:,ii[2:]]
   if min(np.linalg.norm(x-y,axis=1).min(),np.linalg.norm(x+y,axis=1).min())<1e-9:continue
   d=unit(x-y);s=unit(x+y)
   projections[u.block,i,j]=(d,s)
   r=dot(d,d);rs=dot(s,s);a=dot(x,x).mean();b=dot(y,y).mean()
   off=(dot(x,y).mean()+dot(y,x).mean())/2
   rows.append([u.block,u.source,u.tissue,u.kind,u.fold,u.n,i,j,names[i],names[j],i in core and j in core,*r,r.mean(),rs.mean(),a,b,off,(a+b)/2-off,r.mean()-rs.mean()])
 h=save(pd.DataFrame(rows,columns='block source tissue partner_type split donors first second label_1 label_2 intersection T_M T_partner M_partner bias intensity within1 within2 off specificity difference'.split()),'contrast_sources')
 pd.to_pickle(projections,P/'contrast.pkl')
 out=[]
 for (sp,i,j),a in h.groupby(['split','first','second']):
  for k in ['bias','intensity','specificity','difference','T_M','T_partner','M_partner']:
   out.append([sp,i,j,names[i],names[j],i in core and j in core,k,a.donors.sum(),(a[k]>0).sum(),*infer(a[k])])
 w=pd.DataFrame(out,columns='split first second label_1 label_2 intersection metric donors positive sources r low high p'.split())
 # Charge the full family of 55 even when a pair is not measurable.
 def adjust(v):
  assert len(v)<=55
  z=np.r_[v.fillna(1).values,np.ones(55-len(v))]
  return np.where(v.notna(),st.false_discovery_control(z)[:len(v)],np.nan)
 w['q']=w.groupby(['metric','split']).p.transform(adjust)
 save(w,'contrasts')
 s=w[w.metric=='bias'].pivot(index=['label_1','label_2'],columns='split',values=['r','q','sources'])
 s['both']=s.q.max(axis=1,skipna=False)
 print(s.sort_values('both').head(14).round(4))
 print(w[(w.split=='Held out')&w.intersection&w.metric.isin(['bias','intensity'])][['label_1','label_2','metric','sources','r','p','q']].round(5).to_string(index=False))
if __name__=='__main__':run()
