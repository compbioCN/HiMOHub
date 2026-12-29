"""How the four matched-lineage contrasts relate to five bulk branches, without overlapping genes."""
from clinical import *
def run():
 x,s,g,m=pd.read_pickle(B/'private/data.pkl')
 out=[];coverage=[]
 for a in x.itertuples():
  if not a.donors: continue
  y=g[a.project]
  for i,j in selected:
   own=set(sc.G[i])|set(sc.G[j])
   if any(len(set(sc.G[k])&set(y))<max(4,len(sc.G[k])*2/3)for k in [i,j]):continue
   u=coordinates(*[y[[a for a in sc.G[k] if a in y]].mean(1)for k in [i,j]])
   for name,t in tree[tree.branch.notna()].groupby('branch'):
    use=[k for k in t.index if k not in [i,j]and s[a.project][k].notna().all()]
    assert not own.intersection(sum([tree.loc[k,'genes'].split('|')for k in use],[]))
    if len(use)<2:continue
    coverage.append([a.project,names[i],names[j],name,'|'.join(use)])
    values=s[a.project][use].mean(1)
    assert u.index.equals(values.index)
    for term in u:out.append([a.project,a.diagnosis,a.site,a.n,names[i],names[j],term,name,st.spearmanr(u[term],values).statistic])
 save(pd.DataFrame(coverage,columns='project first second branch remaining'.split()),'bridge_members')
 q=save(pd.DataFrame(out,columns='project disease site n first second term branch rho'.split()),'bridge_sources')
 labels=['first','second','term','branch']
 v=q.groupby(labels+['disease'],as_index=False).agg(rho=('rho','mean'),n=('n','sum'),sources=('project','size'))
 result=[]
 for k,t in v.groupby(labels):
  result.append([*k,t.n.sum(),t.sources.sum(),sum(t.rho>0),*infer(t.rho)])
 h=pd.DataFrame(result,columns=labels+' n sources positive diseases rho low high p'.split());h['q']=bh(h.p)
 save(h,'bridge');print(h[h.term.eq('bias')&h.q.lt(.05)].round(4).to_string(index=False))
if __name__=='__main__':run()
