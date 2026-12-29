from load28 import *
from scipy import stats as st
r=pd.read_pickle(P/'sections.pkl')
v=r[r.source.str.startswith('Skin')].groupby(['source','subject','axis','state','band'])['within'].mean().unstack('band')
v['Local']=v.Adjacent-v.Distant
q=v.unstack('state')
u=(q.xs('lesion',axis=1,level=1)-q.xs('reference',axis=1,level=1)).reset_index()
d=[]
for src,f in [('Skin',u),*u.groupby('source')]:
 for ax,y in f.groupby('axis'):
  for term in ['Adjacent','Distant','Local']:
   z=y[term].dropna();t=st.ttest_1samp(z,0)
   d.append([src,ax,term,len(z),z.mean(),*t.confidence_interval(),t.pvalue])
v=pd.DataFrame(d,columns='source axis term n beta lo hi p'.split())
v['q']=st.false_discovery_control(v.p)
output(v,'lesions');print(v[v.source.eq('Skin')&v.term.eq('Adjacent')].round(4).to_string(index=False))
from itertools import combinations
o=[]
for site,h in [('Both',u),*u.groupby('source')]:
 x=h.pivot(index='subject',columns='axis',values='Adjacent')
 for j,k in combinations(x.columns,2):
  z=(x[j]-x[k]).dropna();t=st.ttest_1samp(z,0)
  o.append([site,j,k,len(z),z.mean(),*t.confidence_interval(),t.pvalue])
v=pd.DataFrame(o,columns='source axis comparator n beta lo hi p'.split())
v['q']=st.false_discovery_control(v.p);output(v,'spatial_pair');print(v.query("source=='Both' and (axis=='IFN response' or comparator=='IFN response')").round(5).to_string(index=False))
