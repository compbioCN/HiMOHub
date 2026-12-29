"""Within-person ranking, an additional descriptive endpoint. Read site tables from shared response."""
from pathlib import Path
from itertools import combinations
import pandas as pd,numpy as np
from scipy import stats
D=Path(__file__).resolve().parent
pairs=[('IFN response','Vascular response'),('IFN response','Early response'),('Early response','Cytotoxicity'),('OSM / HBEGF','Cytotoxicity')]
def run(data):
 rng=np.random.default_rng(550631);results=[];histograms=[]
 for cohort in ['IBDome','MSCCR']:
  d=data[cohort+'_regional'].copy()
  a=d[['pid','visit_key','site','injury']].copy()
  def z(x):return (x-x.mean())/x.std(ddof=0)
  for i,(g,h)in enumerate(pairs):
   x,y=z(d[g]),z(d[h])
   for label,ar in [('combined',z(x+y)),('signed',z(x-y)),('absolute',np.abs(z(x-y))),('first',x),('second',y),('S100',d['S100 response'])]:a[str(i)+'_'+label]=ar
  assert a.notna().all().all()
  for sub in ['all','colorectal'] if cohort=='MSCCR'else ['all']:
   b=a if sub=='all' else a[a.site!='Ileum']
   rows=[]
   for (pid,v),r in b.groupby(['pid','visit_key']):
    s=r.sort_values('injury')
    for j,k in combinations(range(len(s)),2):
     if s.iloc[j].injury==s.iloc[k].injury:continue
     u=(np.sign(s.iloc[k,4:].astype(float)-s.iloc[j,4:].astype(float))+1)/2
     u['pid']=pid;u['visit']=v;rows.append(u)
   e=pd.DataFrame(rows);w=e.groupby(['pid','visit']).mean();m=w.groupby('pid').mean()
   B=rng.multinomial(len(m),np.ones(len(m))/len(m),size=9999)/len(m)
   for i,(g,h)in enumerate(pairs):
    V=m.filter(regex='^'+str(i)+'_').copy();V.columns=V.columns.str[2:]
    for test in ['signed','absolute','first','second','S100']:V['combined_minus_'+test]=V.combined-V[test]
    boot=B@V.values;lo,hi=np.quantile(boot,[.025,.975],axis=0)
    null=[.5]*6+[0]*5
    p=stats.ttest_1samp(V.values,np.array(null)[None,:],axis=0).pvalue
    for k,name in enumerate(V):
     for val,count in V[name].value_counts().sort_index().items():
      histograms.append([cohort,sub,g,h,name,val,count])
     results.append([cohort,sub,g,h,len(m),len(w),len(e),name,V[name].mean(),lo[k],hi[k],null[k],p[k]])
 pd.DataFrame(histograms,columns='study subset first second score value frequency'.split()).to_csv(D/'histograms.tsv',sep='\t',index=False,float_format='%.16g')
 r=pd.DataFrame(results,columns='study subset first second people visits comparisons score concordance low high null p'.split())
 r['q']=stats.false_discovery_control(r.p)
 r.to_csv(D/'regional.tsv',sep='\t',index=False,float_format='%.10g')
 print(r[(r.second=='Vascular response')].round(4).to_string(index=False))
if __name__=='__main__':run(pd.read_pickle(D.parents[1]/'shared_response_figures/blood/private/scores.pkl'))
