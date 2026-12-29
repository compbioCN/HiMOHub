"""Balanced depth check of the six S100-by-lineage contrasts."""
from shared import *
from scipy.stats import rankdata
m=read('atac_inputs.tsv').query("project=='GEO/GSE243917'").set_index('sample')
x=read('synovium.tsv.gz',index_col=0).loc[m.index]
assert x.columns.is_unique and x.index.is_unique
n=int(x.sum(axis=1).min())
rng=np.random.default_rng(374)
v1=x.columns.get_indexer(x.columns.intersection(sets['PF004']))
v2=x.columns.get_indexer(x.columns.intersection(sets['PF011']))
# Draw reads only from observed fragments without replacement. Repeated draws yield one estimate per sample.
r=[];r2=[];r3=[]
idx=x.columns.isin(genes)
for a in x.to_numpy():
 sim=rng.multivariate_hypergeometric(a,n,size=60,method='marginals')
 pct=100*(rankdata(sim,axis=1)-.5)/x.shape[1]
 r.append(pct[:,v2].mean()-pct[:,v1].mean())
 rel=100*(rankdata(sim[:,idx],axis=1)-.5)/idx.sum()
 r2.append(rel[:,x.columns[idx].isin(sets['PF011'])].mean()-rel[:,x.columns[idx].isin(sets['PF004'])].mean())
 base0=100*(rankdata(a)-.5)/x.shape[1]
 r3.append(base0[v2].mean()-base0[v1].mean())
for name,r in [('balanced_depth',r),('balanced_panel',r2),('all_promoters',r3)]:
 m['interaction']=r
 m['cell']=m.job.str.split('_').str[-1]
 d=m.pivot(index='donor',columns='cell',values='interaction')
 out=[]
 for a in d.columns.drop('myeloid'):
  v=(d.myeloid-d[a]).dropna().to_numpy()
  mu=v.mean()
  ci=st.t.interval(.95,len(v)-1,loc=mu,scale=st.sem(v))
  p=(abs(np.array(list(product([-1,1],repeat=len(v))))@v/len(v))>=abs(mu)-1e-8).mean()
  out.append(dict(comparator=a,depth=n if name!='all_promoters' else None,promoters=idx.sum() if name=='balanced_panel' else x.shape[1],draws=60 if name!='all_promoters' else 0,n=len(v),estimate=mu,lo=ci[0],hi=ci[1],p=p))
 z=adjust(pd.DataFrame(out))
 save(z,'lineage_'+name)
 print(z.to_string(index=False))
