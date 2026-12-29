from msccr import *
from follow23 import extract
from statsmodels.duration.hazard_regression import PHReg
import json
def cd():
 am=pd.read_table(R/'study_harmonization/bulk/array_map.tsv.gz',dtype=str)
 mp=am[(am.platform=='GPL13158')&am.symbol.isin(sum(G.values(),[]))].set_index('feature').symbol
 assert mp.index.is_unique
 md,genes=pd.read_pickle(R/'cellular_landscape/follow23/private/sources.pkl')
 out={};coverage=[]
 for code in md:
  x=extract.read(code,mp)
  if code=='100833':
   d=pd.read_pickle(R/'tissue_niches/holdout/data/cd.pkl')[-1]
   d=d[d.active.notna()].copy()
   k=['who','site','week']
   a=d[k+['active']].join(x)
   a=a[a.groupby(k).active.transform('nunique').eq(1)].groupby(k).mean().reset_index()
   pd.testing.assert_frame_equal(md[code][k],a[k])
   x=a[x.columns]
  x=x.loc[md[code].index]
  np.testing.assert_allclose(x[['S100A8','S100A9']],genes[code][['S100A8','S100A9']])
  ref=md[code].week.eq({'100833':6,'112366':8,'139179':26}[code])
  gg={k:[q for q in v if q in x and x.loc[ref,q].std()>0] for k,v in G.items()}
  for k,g in gg.items():
   coverage.append(['GSE'+code,k,len(G[k]),len(g),'|'.join(g),'|'.join(sorted(set(G[k])-set(g))) or '-'])
   assert len(g)>=.8*len(G[k])
  score=z(pd.DataFrame({k:z(x[g],ref).mean(1,skipna=False)for k,g in gg.items()}),ref)
  assert np.isfinite(score).all().all()
  out[code]=md[code].join(score)
 save(pd.DataFrame(coverage,columns='study panel target measured genes omitted'.split()),'cdgenes')
 pd.to_pickle(out,P/'cd.pkl')
def transfer(d,exact):
 # Matched by diagnosis and target site, optionally also specifying test site.
 rows=[]
 for (pid,v),g in d.groupby(['pid','visit']):
  n=len(g)
  if n<2:continue
  assert g.site.nunique()==n
  sites=g.site.tolist()
  cases=g.case.values
  Y=g[['T'+k for k in G]].to_numpy()
  for i,j in combinations(range(n),2):
   for q,r in [(i,j),(j,i)]:
    st=(g.dx.iloc[0],sites[q],sites[r] if exact else 'Any')
    rows.append([pid,st,cases[q],1/(n*(n-1)),v,*Y[q],*Y[r]])
 a=pd.DataFrame(rows,columns=['pid','stratum','case','w','visit',*['L'+k for k in G],*['R'+k for k in G]])
 a['w']/=a.groupby('pid').w.transform('sum')
 ids=pd.factorize(a.pid)[0]
 n=ids.max()+1
 num=np.zeros((len(G)*2,n+1));den=np.zeros(n+1);n_pairs=0
 for _,z0 in a.groupby('stratum'):
  if z0.case.nunique()<2:continue
  q=z0[z0.case];r=z0[~z0.case];i=ids[q.index];j=ids[r.index]
  weight=q.w.values[:,None]*r.w.values[None,:]*(i[:,None]!=j[None,:])
  def sumw(x):
   s=x.sum()
   return np.r_[s,s-np.bincount(i,x.sum(1),n)-np.bincount(j,x.sum(0),n)]
  n_pairs+=(weight>0).sum()
  den+=sumw(weight)
  for ix,col in enumerate(a.columns[5:]):
   num[ix]+=sumw((np.sign(q[col].values[:,None]-r[col].values[None,:])+1)*.5*weight)
 if (den<=0).any():return None
 auc=num/den;u={k:auc[i]-auc[i+3] for i,k in enumerate(G)}
 support=(den[0]-den[1:]>1e-12).sum()
 return [n,support,n_pairs],auc,u
def validation(cd):
 t,s=pd.read_pickle(P/'profiles.pkl')
 t['case']=t.h.gt(0); t['site']=t.tissue
 g=t.rename(columns={k:'T'+k for k in G})
 s['visit']=0
 inputs={'MSCCR':s,'MSCCR remission':s[s.endoremiss==1],'IBDome':g}
 for k in ['100833','139179']:
  m=cd[k].dropna(subset=['score']).copy()
  m['dx']='CD';m['case']=m.score.gt(0)
  inputs['GSE'+k]=m.rename(columns={'who':'pid','week':'visit',**{k:'T'+k for k in G}})
 rows=[];diff=[]
 for key,d in inputs.items():
  for exact in [False,True]:
   model=transfer(d,exact)
   if not model:continue
   ns,auc,comp=model
   for i,k in enumerate(G):
    rows.append([key,exact,*ns,k,auc[i,0],auc[i+3,0],*estimate(comp[k])])
    if k!='IFN':diff.append([key,exact,*ns,k,'IFN',*estimate(comp[k]-comp['IFN'])])
 columns='study match_remote people support slot_pairs panel '
 for values,suffix,label in [(rows,'same other','transfer'),(diff,'reference','specificity')]:
  d=pd.DataFrame(values,columns=(columns+suffix+' difference lo hi p').split())
  d=fdr(d,'match_remote')
  print(d.round(4).to_string(index=False))
  if label=='transfer':
   ref=pd.read_table(O/f'{prefix}sampling.tsv').query('target=="Target region" and left=="Local" and right=="Other"')
   np.testing.assert_allclose(d[d.study.str.startswith('MSCCR')&~d.match_remote].difference,ref.difference)
  save(d,label)
def follow(cd):
 rows=[];pairs={'100833':(6,22),'112366':(8,44),'139179':(26,52)}
 for k,d in cd.items():
  a,b=pairs[k]
  t=d.set_index(['who','site','week'])
  r=t.xs(a,level='week').join(t.xs(b,level='week').add_suffix('_later'),how='inner').reset_index()
  r=r[r.score.eq(0)].dropna(subset=['score_later']).copy()
  r['event']=r.score_later.gt(0)
  if r.who.nunique()<20:continue
  w=1/r.groupby('who').event.transform('size')
  for g in G:
   X=sm.add_constant(r[[g]]);y=r.event*100.
   if len(r)==r.who.nunique():
    fit=sm.OLS(y,X).fit(cov_type='HC3',use_t=True)
   else:
    fit=sm.WLS(y,X,weights=w).fit(cov_type='cluster',cov_kwds={'groups':r.who},use_t=True)
   rows.append(['GSE'+k,a,b,len(r),r.who.nunique(),r.event.sum(),r[r.event].who.nunique(),g,fit.params[g],*fit.conf_int().loc[g],fit.pvalues[g]])
 d=pd.DataFrame(rows,columns='study week later sites people events event_people panel pp_per_sd lo hi p'.split())
 d['q']=stats.false_discovery_control(d.p)
 print(d.round(4));save(d,'reactivation')
 x,m=pd.read_pickle(R/'cellular_landscape/core23/private/study.pkl')['169360']
 a=pd.DataFrame([dict(u.split(': ',1) for u in json.loads(l) if ': ' in u)for l in m.characteristics_json],index=m.index)
 a=a[a['remission status'].isin(['Relapsed','Non-relapsed'])]
 event=a['remission status'].eq('Relapsed').astype(int);time=a['remission duration'].astype(float)
 y=z(x.loc[a.index,['S100A8','S100A9']],a.index).mean(axis=1)
 y=z(y,a.index)
 fit=PHReg(time.values,y.values[:,None],status=event.values,ties='efron').fit(disp=0)
 save(pd.DataFrame([['GSE169360','A8/A9',len(y),event.sum(),*np.exp([fit.params[0],*fit.conf_int()[0]]),fit.pvalues[0]]],columns='study panel people events hr lo hi p'.split()),'relapse')
if __name__=='__main__':
 cd()
 c=pd.read_pickle(P/'cd.pkl')
 validation(c)
 follow(c)
