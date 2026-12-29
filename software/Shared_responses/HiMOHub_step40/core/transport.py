"""Partial conjunction across the discovery/test strata. Bulk verification of donor-level score reliability."""
from clinical import *
def combined():
 idx=['first','second','label_1','label_2','metric']
 u=contrasts.pivot(index=idx,columns='split',values=['sources','donors','positive','r','low','high','p'])
 u.columns=['_'.join(row).replace('Held out','test').replace('Discovery','train')for row in u]
 u=u.reset_index()
 lost=pd.read_table(O/'contrast_genes.tsv').query('eligible==False')
 assert len(lost)==1
 u=pd.concat([u,pd.concat([lost[idx[:-1]].assign(metric=k) for k in u.metric.unique()])],ignore_index=True)
 u['p_joint']=np.where(u.r_train.gt(0)&u.r_test.gt(0),np.maximum(u.p_train,u.p_test),1)
 u['q_joint']=u.groupby('metric').p_joint.transform(bh)
 print(u[u.q_joint<.05].groupby('metric').size());print(u[(u.metric=='bias')&(u.q_joint<.05)].round(4).to_string(index=False))
 assert u.groupby('metric').size().eq(55).all()
 assert set(map(tuple,u.query("metric=='bias' and q_joint<0.05")[idx[:2]].values))==set(selected)
 save(u,'paired_replication')
def transport():
 x,s,g,m=pd.read_pickle(B/'private/data.pkl');t=[]
 for a in x.itertuples():
  y=g[a.project]
  for i,j in selected:
   panels=[sc.G[i][::2],sc.G[i][1::2],sc.G[j][::2],sc.G[j][1::2]]
   meas=[[k for k in l if k in y] for l in panels]
   if any(len(v)<max(2,len(k)*2/3)for v,k in zip(meas,panels)):continue
   l=[y[z].mean(1)for z in meas]
   u=coordinates(l[0],l[2]);v=coordinates(l[1],l[3])
   for term in u:
    t.append([a.split,a.project,a.diagnosis,a.site,a.n,names[i],names[j],term,st.spearmanr(u[term],v[term]).statistic])
 d=save(pd.DataFrame(t,columns='split project disease site people_or_samples first second metric rho'.split()),'bulk_split_sources')
 h=d.groupby(['split','disease','first','second','metric'],as_index=False).agg(rho=('rho','mean'),n=('people_or_samples','sum'),sources=('project','size'))
 save(h,'bulk_diseases')
 out=[]
 for k,y in h.groupby(['split','first','second','metric']):
  out.append([*k,y.n.sum(),y.sources.sum(),(y.rho>0).sum(),*infer(y.rho)])
 q=pd.DataFrame(out,columns='split first second metric n sources positive diseases rho low high p'.split());q['q']=bh(q.p)
 save(q,'bulk_reliability');print(q[q.split.eq("Donors")].round(4).to_string(index=False))
def headtohead():
 # Local differences within visit and absolute standardized group strengths between matrices.
 b=pd.read_pickle(D.parent/'blood/private/scores.pkl')
 drows=[]
 for study in ['MSCCR','IBDome']:
  d=b[study+'_regional']
  def delta(x):return x-x.groupby(d.visit_key).transform('mean')
  Z=delta(pd.get_dummies(d.site,dtype=float)); U=Z.iloc[:,qr(Z.to_numpy(),pivoting=True,mode='economic')[2][:np.linalg.matrix_rank(Z)]]
  w=1/d.groupby('visit_key').site.transform('size')/d.groupby('pid').visit_key.transform('nunique')
  for i,j in selected:
   x=coordinates(d[names[i]],d[names[j]])
   rot=pd.DataFrame({'difference':(x.intensity-x.bias)/2,'sum':(x.intensity+x.bias)/2})
   a=model(delta(d.injury),delta(rot),U,d.pid,w)[0]
   drows.append([study,names[i],names[j],d.pid.nunique(),*a[1:]])
 h=pd.DataFrame(drows,columns='study first second n intensity_minus_bias low high p'.split());h['q']=bh(h.p);save(h,'local_direct');print(h.round(5).to_string(index=False))
if __name__=='__main__':combined();transport();headtohead()
