from analysis import *
import statsmodels.api as sm
t,_,_,_,_=pd.read_pickle(R/'response_endotypes/core28/private/bridge.pkl')
_,x=pd.read_pickle(R/'cellular_landscape/phenotype/private/IBD.pkl')
x=x.loc[t.index]
p=read(O/'protein_input.tsv')
pp=p[p.study=='IBDome'].drop_duplicates('gene').set_index('gene').feature.str.split('|').str[-1]
g=sorted(set(pp.index)&set(x.columns))
assert len(g)==17
targets=list(t.loc[:,'4E-BP1':'uPA'].columns)
u=t[t[targets].notna().any(axis=1)].copy()
assert u.groupby('visit_key')[targets].nunique().max().max()==1
u=u[u.groupby('pid').visit.transform('min')==u.visit]
x=x.loc[u.index].groupby(u.pid).mean()
u=u.groupby('pid').agg({**{k:'mean' for k in ['injury','ileal']},**{k:'first'for k in targets+['uc','age','female','Berlin']}})
assert u.index.equals(x.index)
def compare(k,y,z,group):
 for adjust in [False,True]:
  for dx in ['Both','CD','UC']:
   b=u[['ileal','uc','age','female','Berlin']+(['injury'] if adjust else [])].copy()
   b['y']=y
   b['x']=z
   if dx!='Both':b=b[b.uc==int(dx=='UC')]
   b=b.dropna().rank()
   a=(b-b.mean())/b.std()
   a=a.loc[:,a.notna().all()]
   o=a.pop('y')
   f=sm.OLS(o,sm.add_constant(a)).fit(cov_type='HC3',use_t=True)
   rows.append([k,group,dx,adjust,len(o),f.params.x,*f.conf_int().loc['x'],f.pvalues.x])
rows=[]
for k in g: compare(k,u[pp[k]],x[k],'Same target')
for sig in ('PF004','PF011'):
 xg=sorted((gs[sig]&set(x.columns))-set(g)-{'IDO1'})
 assert len(xg)>=15
 z=x[xg].apply(lambda v:(v-v.mean())/v.std()).mean(axis=1)
 print(sig,len(xg))
 for k in sorted(gs[sig]&set(g)):
  compare(k,u[pp[k]],z,cat.loc[sig,'name'])
 if sig=='PF004':compare('IDO1 RNA',x.IDO1,z,'Tissue IFN')
q=pd.DataFrame(rows,columns='feature test dx injury_adjusted n beta lo hi p'.split())
q['q']=q.groupby(['dx','injury_adjusted','test']).p.transform(BH)
q['q_all']=BH(q.p)
print(q.query('dx=="Both" and not injury_adjusted').sort_values('p').to_string(index=False))
save(q,'paired')
# Link all tested genes and protein evidence to each reference program, independently of its RNA name.
res=[]
for sig,genes in gs.items():
 for kind in ['subjects','recurrent_blood']:
  r=read(O/(kind+'.tsv'))
  v=r[r.gene.isin(genes)]
  y=v[v.q<.05]
  res.append([cat.loc[sig,'name'],kind,len(genes),len(v),len(y),'|'.join(sorted(v.gene)),'|'.join(sorted(y.gene)),v.q.min(),'|'.join(sorted(genes&set(g))),'|'.join(sorted(genes))])
save(pd.DataFrame(res,columns='program scope genes tested recurrent matched_proteins recurrent_proteins lowest_q paired_IBDome program_genes'.split()),'program_evidence')
# Paired bootstrap. Resample a patient and all matched outcomes together, recompute
# centering, scaling, across-person ranks, adjusted regressions and target means.
def pairs():
  target=['CXCL9','CXCL10','CXCL11','S100A12','CXCL8']
  blocks=[sorted((gs[k]&set(x.columns))-set(g)-{'IDO1'}) for k in ['PF004','PF011']]
  a=x[sum(blocks,[])].to_numpy(float)
  base=np.c_[x[target].to_numpy(float),u[pp.loc[target]].to_numpy(float),u[['ileal','uc','age','female','Berlin','injury']].to_numpy(float)]
  assert np.isfinite(base).all() and np.isfinite(a).all()
  def fit(ix):
   y=a[ix];y=(y-y.mean(1,keepdims=True))/y.std(1,keepdims=True)
   z=np.concatenate([base[ix],y[:,:,:len(blocks[0])].mean(2,keepdims=True),y[:,:,len(blocks[0]):].mean(2,keepdims=True)],axis=2)
   z=stats.rankdata(z,axis=1);z=(z-z.mean(1,keepdims=True))/z.std(1,keepdims=True)
   C=z.transpose(0,2,1)@z
   values=[]
   for adj in (False,True):
    keep=list(range(10,15+int(adj)))
    pc=C-C[:,:,keep]@np.linalg.inv(C[:,keep][:,:,keep])@C[:,keep,:]
    aa=np.arange(5);bb=aa+5;cc=np.array([16,16,16,17,17])
    ds=pc[:,aa,bb]/pc[:,aa,aa]-pc[:,cc,bb]/pc[:,cc,cc]
    values+=[np.c_[ds,ds.mean(1),ds[:,:3].mean(1),ds[:,3:].mean(1)]]
   return np.stack(values,axis=-1)
  rng=np.random.default_rng(37316)
  sims=np.concatenate([fit(rng.integers(0,len(u),size=(100,len(u)))) for _ in range(50)])
  est=fit(np.arange(len(u))[None,:])[0]
  rows=[]
  for i,k in enumerate(target+['Mean, five targets','Mean, IFN targets','Mean, S100 targets']):
   for j in (0,1):
    v=sims[:,i,j]
    p=min(1,2*(1+min((v>=0).sum(),(v<=0).sum()))/(len(v)+1))
    rows.append([k,bool(j),len(u),est[i,j],*np.quantile(v,[.025,.975]),p])
  diff=pd.DataFrame(rows,columns='target injury_adjusted n difference lo hi p_boot'.split())
  diff['q_boot']=BH(diff.p_boot)
  save(diff,'paired_contrasts')
  print(diff.to_string(index=False))
pairs()
