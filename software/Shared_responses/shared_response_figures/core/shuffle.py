"""Is a contrast more coherent than random partitions of exactly its component genes?"""
from inputs import *
def unit(m):return m/np.maximum(np.linalg.norm(m,axis=0),1e-8)
def run():
 rng=np.random.default_rng(402211)
 groups=pd.read_table(O/'contrast_genes.tsv')
 d=pd.read_table(O/'contrast_sources.tsv').query("split=='Held out'")
 blocks={}
 for u in roster.query('fold=="Held out"').itertuples():
  t,ix=sc.get(u)
  blocks[u.block]=[(sc.Z[i],np.eye(len(i))-sc.cov(a)@np.linalg.pinv(sc.cov(a))) for i,a in zip(ix,t)]
 out=[];nulls={};B=3999
 for row in groups[groups.eligible].itertuples():
  x,y=row.kept_1.split('|'),row.kept_2.split('|')
  h=d[d['first'].eq(row.first)&d.second.eq(row.second)]
  if len(h)<4:continue
  arms=[]
  for j in range(2):
   left=x[j::2];right=y[j::2];genes=left+right
   ix=[sc.genes.index(k)for k in genes]
   W=(rng.random((B,len(ix))).argsort(1)<len(left)).astype(float).T
   W=np.c_[np.arange(len(ix))<len(left),W]
   arms.append((ix,W))
  obs=[]
  for s in h.itertuples():
   expr=[]
   for arr,M in blocks[s.block]:
    vv=[]
    for ix,W in arms:
     e=arr[:,ix];v=np.isfinite(e).astype(float)
     assert v.sum(0).min() in [0,len(v)]
     def score(w):
      z=np.nan_to_num(e)@w/np.maximum(v@w,1)
      return unit(M@st.rankdata(z,axis=0))
     vv.append(unit(score(W)-score(1-W)))
    expr.append(vv)
   rr=np.mean([(expr[i][0]*expr[j][1]).sum(0)for i,j in itertools.permutations(range(3),2)],axis=0)
   np.testing.assert_allclose(rr[0],s.bias,atol=1e-7);obs.append(rr)
  z=np.mean(obs,axis=0);nul=z[1:];nulls[row.first,row.second]=z
  out.append([row.label_1,row.label_2,len(h),h.donors.sum(),z[0],np.mean(nul),np.quantile(nul,.025),np.quantile(nul,.975),z[0]-np.mean(nul),(1+(nul>=z[0]).sum())/(B+1)])
 q=pd.DataFrame(out,columns='first second sources donors observed null_avg null025 null975 difference p'.split())
 q['q']=st.false_discovery_control(np.r_[q.p,np.ones(55-len(q))])[:len(q)]
 save(q,'shuffled_genes');pd.to_pickle(nulls,P/'shuffles.pkl')
 print(q.nsmallest(12,'q').round(5).to_string(index=False))
if __name__=='__main__':run()
