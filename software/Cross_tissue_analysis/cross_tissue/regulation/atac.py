from shared import *
from itertools import combinations
import statsmodels.api as sm
from functools import lru_cache
s=read(ext/'summary.tsv')
s=s[s.modality.str.contains('ATAC')&~s.job.str.contains('148403')].copy()
assert len(s)==19
s0=read('synovium.tsv.gz',index_col=0)
calls={p:(read('calls_'+p+'.tsv.gz',index_col=0)>0).astype(float) for p in ['112654','282992']}
out=[];cov=[];raw=[]; scores=[]; donors=[]
for k in s.itertuples():
 j=k.job
 src=ext/'input'/j
 m=read(src/'design.tsv').set_index('sample');assert m.donor.is_unique
 donors.append(m.assign(job=j,project=k.project).reset_index())
 if '243917' in j: Y=s0.loc[m.index]
 elif j.startswith('BW'):
  ys=[]
  for a in m.index:
   t=read(Path('tracks')/(a+'.tsv')).set_index('symbol').signal
   v=read(ext/'tracks'/(a+'.tsv')).set_index('symbol').signal
   np.testing.assert_allclose(t.loc[v.index],v,atol=1e-7)
   ys.append(t)
  Y=pd.DataFrame(ys,index=m.index)
 elif j.startswith('ATAC'):Y=calls[j.split('_')[1]].loc[m.index]
 else:Y=pd.DataFrame(read(src/'matrix.tsv.gz',header=None).values.T,index=m.index,columns=read(src/'features.tsv').symbol)
 assert not Y.isna().any().any() and Y.columns.is_unique
 Y=Y.loc[:,Y.columns.intersection(genes)]
 Z=100*(Y.rank(axis=1)-.5)/Y.shape[1]
 raw.append(Z.assign(job=j,sample=Z.index))
 v={}
 for id,gs in sets.items():
  g=sorted(set(gs)&set(Y.columns));ok=len(g)>=max(4,len(gs)/2)
  cov.append(dict(job=j,program=names[id],signature=id,total=len(gs),measured=len(g),eligible=int(ok),genes='|'.join(g),universe=Y.shape[1]))
  if ok:v[id]=Z[g].mean(axis=1)
 A=pd.DataFrame(v)
 scores.append(A.assign(job=j,sample=m.index,donor=m.donor,arm=m.arm))
 case=m.arm.eq('case')
 assert case.sum()==k.n_case and (~case).sum()==k.n_control
 A=A.loc[:,A.std()>1e-8]
 if k.adjust=='log_peaks':
  for id in A:
   fit=sm.OLS(A[id],sm.add_constant(pd.DataFrame({'case':case.astype(float),'log_peaks':m.log_peaks}))).fit(cov_type='HC3',use_t=True)
   out.append(dict(job=j,signature=id,estimate=fit.params['case'],lo=fit.conf_int().loc['case',0],hi=fit.conf_int().loc['case',1],p=fit.pvalues['case'],method='HC3 adjusted log peaks'))
 else:
  c=A[case].values;b=A[~case].values
  stat=st.ttest_ind(c,b,equal_var=False,axis=0);ci=stat.confidence_interval()
  diff=c.mean(axis=0)-b.mean(axis=0)
  masks=np.array([np.isin(np.arange(len(m)),ix) for ix in combinations(range(len(m)),len(c))])
  perm=(masks/len(c)-(~masks)/len(b))@A.values
  p=(abs(perm)>=abs(diff)-1e-9).mean(axis=0)
  for q,id in enumerate(A):
   out.append(dict(job=j,signature=id,estimate=diff[q],lo=ci.low[q],hi=ci.high[q],p=p[q],method='Exact label permutation, Welch CI'))
save(pd.concat(donors,ignore_index=True),'atac_inputs')
save(pd.concat(raw,ignore_index=True),'atac_gene_ranks')
save(pd.DataFrame(cov),'atac_coverage')
z=adjust(pd.DataFrame(out)).merge(s[['job','project','tissue','contrast','n_case','n_control']],on='job')
z['program']=z.signature.map(names)
save(z,'atac_condition')
M=pd.concat(scores,ignore_index=True)
save(M,'atac_scores')
Y=M[M.job.str.contains('243917')].copy()
Y['lineage']=Y.job.str.split('_').str[-1]
D=Y.set_index(['lineage','donor']).reindex(columns=list(sets))
D=D.dropna(axis=1,how='all')
R=Y[['job','sample','lineage','donor']].set_index('sample').join(pd.concat(raw).set_index('sample')[['S100A8','S100A9']])
@lru_cache(None)
def signs(n):return np.array(list(product([-1,1],repeat=n)),float)
def paired(diff):
 n=len(diff);v=diff.values
 mu=v.mean();ci=st.t.interval(.95,n-1,loc=mu,scale=st.sem(v))
 return dict(n=n,estimate=mu,lo=ci[0],hi=ci[1],p=(abs(signs(n)@v/n)>=abs(mu)-1e-9).mean())
def compare(D,cats):
 rows=[];raw=[]
 for a in cats:
  diff=(D.loc['myeloid']-D.loc[a]).dropna()
  for k in diff:
   if diff[k].std()<1e-8:continue
   rows.append(dict(comparator=a,signature=k,**paired(diff[k])))
  v=diff.PF011-diff.PF004
  rows.append(dict(comparator=a,signature='interaction',**paired(v)))
  raw.append(diff.assign(comparator=a,interaction=v).reset_index())
 t=pd.DataFrame(rows)
 t['program']=t.signature.map({**names,'interaction':'S100 minus IFN'})
 z=pd.concat([adjust(t[t.signature.eq('interaction')==b].copy()) for b in [False,True]],ignore_index=True)
 return z,pd.concat(raw)
cats=['Tcell','Bcell','NK','plasma','endothelial','fibroblast']
f,v=compare(D,cats)
save(f,'lineage_effect');save(v,'lineage_difference')
B=pd.concat(raw).set_index('sample').loc[Y['sample']]
U=Y.set_index('sample')[['donor','lineage']]
for k in core:
 h=sorted(set(sets[k])&set(s0.columns)-{'ANKRD22','UTY','S100A8','S100A9','S100A12'})
 U[k]=B[h].mean(axis=1)
save(compare(U.set_index(['lineage','donor']),cats)[0],'lineage_no_shared_or_S100')
print(z.shape,(z.q<.05).sum())
print(z[z.signature.isin(core)].sort_values('p')[['job','program','estimate','p','q']].head())
print(f[f.signature.isin(core+['interaction'])].round(4).to_string(index=False))
