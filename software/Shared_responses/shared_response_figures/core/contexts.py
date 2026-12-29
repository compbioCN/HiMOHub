"""Case-reference comparisons across all established bulk strata."""
from clinical import *
sys.path.insert(0,str(R/'program_catalog/discovery'))
import transfer as tx
def context():
 out=[]
 for a in tx.plans.itertuples():
  X,y=tx.design(a)
  for i,j in selected:
   g1=[k for k in sc.G[i] if k in y];g2=[k for k in sc.G[j]if k in y]
   if len(g1)<.8*len(sc.G[i])or len(g2)<.8*len(sc.G[j]):continue
   v=coordinates(y[g1].mean(1),y[g2].mean(1))*np.sqrt((len(y)-1)/len(y))
   b,lo,hi,p=tx.fit(X,v.to_numpy(),a.covariates=='pair',y.index)
   for idx,term in enumerate(v):
    out.append([a.idx,a.project,a.block,a.disease_id,a.disease,a.compartment,a.group1,a.group0,a.assay,a.covariates,int(a.n1)+int(a.n0),names[i],names[j],term,len(g1),len(g2),b[idx],lo[idx],hi[idx],p[idx]])
 d=pd.DataFrame(out,columns='id project block dx disease site case reference platform covariates n first second metric n1 n2 effect low high p'.split())
 fields=['dx','disease','site','first','second','metric']
 d=d.sort_values(['n','id'],ascending=[False,True])
 d['use']=~d.duplicated(fields+['block']);save(d,'bulk_context_sources')
 rows=[]
 for k,h in d[d.use].groupby(fields):
  if len(h)<4:continue
  rows.append([*k,h.n.sum(),(h.effect>0).sum(),*infer(h.effect)])
 q=pd.DataFrame(rows,columns=fields+' n positive sources effect low high p'.split());q['q']=bh(q.p)
 save(q,'bulk_context')
 print(len(d),d.id.nunique(),d.block.nunique(),len(q),len(q[q.q<.05]));print(q[(q.q<.05)&(q.metric=='bias')].round(5).to_string(index=False))
if __name__=='__main__':context()
