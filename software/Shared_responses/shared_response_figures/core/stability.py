"""Compare opposite bowel regions and repeat observations within fixed patients."""
from clinical import *
from scipy.stats import rankdata
def get():
 b=pd.read_pickle(D.parent/'blood/private/scores.pkl')
 for study in ['IBDome','MSCCR']:
  d=b[study+'_regional'].copy()
  d['region']=np.where(d.site.str.lower().str.contains('ileum'),'Ileum','Colon')
  h=d.groupby(['pid','visit_key','region']).mean(numeric_only=True).unstack('region').dropna(subset=[('injury','Ileum'),('injury','Colon')]).groupby(level=0).mean()
  yield study+' sites',h.xs('Ileum',axis=1,level=1),h.xs('Colon',axis=1,level=1)
 d,x=pd.read_pickle(D.parent/'blood/private/cd.pkl')
 v=d[d.active.notna()].copy()
 key=['who','week','site'];v=v[v.groupby(key).active.transform('nunique')==1]
 t=x.loc[v.index].groupby([v[k]for k in key]).mean()
 base=t.xs(0,level='week')
 Y=(t-base.mean())/base.std(ddof=0)
 h=pd.read_table(D.parent/'blood/public/coverage.tsv').query('panel=="GSE100833" and eligible')
 a=pd.DataFrame({j.program:Y[j.genes.split('|')].mean(1,skipna=False)for j in h.itertuples()})
 a['injury']=v.groupby(key).active.first()
 site=a.xs(0,level='week').reset_index()
 site['region']=np.where(site.site=='Terminal Ileum','Ileum','Colon')
 s=site.groupby(['who','region']).mean(numeric_only=True).unstack('region').dropna(subset=[('injury','Ileum'),('injury','Colon')])
 yield 'GSE100833 sites',s.xs('Ileum',axis=1,level=1),s.xs('Colon',axis=1,level=1)
 for t in [6,22]:
  X=a.xs(0,level='week');Y=a.xs(t,level='week');ix=X.index.intersection(Y.index)
  yield 'GSE100833 week '+str(t),X.loc[ix].groupby(level=0).mean(),Y.loc[ix].groupby(level=0).mean()
def corr(x,y):
 a=rankdata(x,axis=1);b=rankdata(y,axis=1)
 a-=a.mean(1,keepdims=True);b-=b.mean(1,keepdims=True)
 return (a*b).sum(1)/np.sqrt((a*a).sum(1)*(b*b).sum(1))
def run():
 out=[]
 for k,(study,x,y)in enumerate(get()):
  assert x.index.equals(y.index) and x.index.is_unique
  rng=np.random.default_rng(1211+k);n=len(x)
  take=rng.integers(n,size=(2500,n))
  for i,j in selected:
   # Reference the first compartment for repeated measures. All spatial comparisons use separate regional scales.
   a=coordinates(x[names[i]],x[names[j]]);b=coordinates(y[names[i]],y[names[j]])
   if 'week' in study:
    l,r=[(y[names[c]]-x[names[c]].mean())/x[names[c]].std(ddof=0)for c in [i,j]]
    b=pd.DataFrame(dict(bias=l-r,intensity=l+r))
   rhos=[];vv=[]
   for term in a:
    cv=st.spearmanr(a[term],b[term]);rr=corr(a[term].values[take],b[term].values[take])
    out.append([study,n,names[i],names[j],term,cv.statistic,*np.quantile(rr,[.025,.975]),cv.pvalue])
    rhos.append(cv.statistic);vv.append(rr)
   dd=vv[0]-vv[1];q=(min((dd<=0).sum(),(dd>=0).sum())+1)*2/(len(dd)+1)
   out.append([study,n,names[i],names[j],'bias minus intensity',rhos[0]-rhos[1],*np.quantile(dd,[.025,.975]),min(1,q)])
 h=pd.DataFrame(out,columns='study n first second term rho low high p'.split());h['q']=bh(h.p)
 save(h,'stability')
 print(h[h.second.eq('Vascular response')].round(4).to_string(index=False));print(h[h.term.str.contains('minus')&h.q.lt(.05)])
if __name__=='__main__':run()
