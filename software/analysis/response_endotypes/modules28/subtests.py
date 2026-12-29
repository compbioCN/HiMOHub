from screen import *
from itertools import combinations
q,v,g=pd.read_pickle(P/'subcounts.pkl')
roster=read(O/'Module28_roster.tsv')
arms=read(R/'program_catalog/coordination/arm_definitions.tsv').query('arm!="Stress"')
pan={r.arm:[u for u in r.genes.split('|') if u not in ['IFIT1','CXCL8','IL1B']]for r in arms.itertuples()}
labels=read(R/'cellular_landscape/design/public/clusters.tsv').set_index('cluster').name
names=list(pan)
assert len(set(sum(pan.values(),[])))==sum(map(len,pan.values()))
for k,t in pan.items():print(k,t)
def compute2(Q,V,G):
 mask=np.zeros((len(G),6))
 for j,z in enumerate(pan.values()):
  for k in range(2):
   for u in z[k::2]:mask[G.index(u),2*j+k]=1.
 count=np.isfinite(V)@mask
 expr=(np.nan_to_num(V)@mask)/np.maximum(1,count)
 expr[count<.8*mask.sum(0)]=np.nan
 covg=(V>0)@mask/np.maximum(1,count)
 return expr,covg
def estimate(h,Y,C,Q):
 R=[];ok=np.ones(6,bool)
 for ix in h:
  K=cov(Q.loc[ix]);df=len(ix)-np.linalg.matrix_rank(K)
  if df<3:return
  z=Y[ix];X,a=resid(np.nan_to_num(z),K)
  ok&=a&(C[ix].mean(0)>=.1)&np.isfinite(z).all(0)
  R.append(X)
 ok=ok.reshape(-1,2).all(1)
 M=R[0].T@R[1]
 for i in range(3):
  for j in range(i,3):
   if not(ok[i] and ok[j]):continue
   if i==j:value=(M[2*i,2*i+1]+M[2*i+1,2*i])/2
   else:value=(M[2*i:2*i+2,2*j:2*j+2].mean()+M[2*j:2*j+2,2*i:2*i+2].mean())/2
   yield names[i],names[j],value
def test():
 Y,C=compute2(q,v,g);Y2,C2=compute2(x,Z,genes)
 src=[]
 def row(I,l,r,a,b,val,n,scope):
  return dict(source=I.source,fold=I.fold,project=I.project,tissue=I.tissue,scope=scope,T_id=l,MonoMac_id=r,T=labels.get(l,l),MonoMac=labels.get(r,r),first=a,second=b,r=val,n=n)
 for I in roster.itertuples():
  if I.fold=='Set aside':continue
  u,h=get(I)
  for a,b,r in estimate(h[:2],Y2,C2,x):
   src.append(row(I,'T','MonoMac',a,b,r,len(h[0]),'Lineage'))
  sel=q[q.block.eq(I.block)]
  for l,h1 in sel[sel.lineage.eq('T')].groupby('cluster'):
   for r,h2 in sel[sel.lineage.eq('MonoMac')].groupby('cluster'):
    ix=h1.reset_index().merge(h2.reset_index(),on='uid')
    if len(ix)<8:continue
    for a,b,v1 in estimate([ix.index_x.to_numpy(),ix.index_y.to_numpy()],Y,C,q):
     src.append(row(I,l,r,a,b,v1,len(ix),'Subtype'))
 d=pd.DataFrame(src);save(d,'subtype_studies')
 return d
def meta2(d):
 s=d[d.scope=='Subtype'].groupby(['fold','source','project','tissue','first','second']).r.agg(['size','mean']).reset_index().rename(columns=dict(size='pairs',mean='r'));s['scope']='Subtype'
 l=d[d.scope=='Lineage'].drop(columns=['T','T_id','MonoMac_id','MonoMac','n'])
 s=pd.concat([s,l]);save(s,'lineage_studies')
 out=[]
 def f(k,z):
  if len(z)<4:return
  m,a,b,p=calc(z);out.append({**k,'sources':len(z),'mean_r':m,'lo':a,'hi':b,'p':p})
 for (fold,scope),h in s.groupby(['fold','scope']):
  a=h.pivot(index='source',columns=['first','second'],values='r')
  for (i,j),t in a.items():
   st=dict(fold=fold,scope=scope,first=i,second=j)
   f(dict(**st,measure='Mean'),t.dropna())
   if i!=j and (i,i) in a.columns and (j,j) in a.columns:
    f(dict(**st,measure='Difference'),((a[i,i]+a[j,j])*.5-t).dropna())
 u=pd.DataFrame(out);u['q']=u.groupby(['fold','scope']).p.transform(bh);save(u,'lineages')
 print(u.query('fold=="Held out"').round(4).to_string(index=False))
 out=[]
 for (fold,l,m,first,second),h in d[d.scope=='Subtype'].groupby(['fold','T_id','MonoMac_id','first','second']):
  f(dict(fold=fold,T_id=l,MonoMac_id=m,T=labels[l],MonoMac=labels[m],first=first,second=second,donor_records=h.n.sum()),h.r)
 z=pd.DataFrame(out);z['q']=z.groupby('fold').p.transform(bh);save(z,'subtypes');print(z.groupby('fold').size());print(z[z.fold=='Held out'].sort_values('q').head(5).to_string(index=False))
if __name__=='__main__':
 save(pd.DataFrame([dict(arm=k,first='|'.join(v[::2]),second='|'.join(v[1::2]))for k,v in pan.items()]),'subtype_arms')
 meta2(test())
