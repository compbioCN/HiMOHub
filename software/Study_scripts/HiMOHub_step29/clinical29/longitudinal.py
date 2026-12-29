"""External UC study transfers. Use paired observations and the unfiltered baseline cohort for scaling."""
from read import *
from scipy import stats
import statsmodels.api as sm
def save(x,k):
 x.to_csv(O/f'{prefix}{k}.tsv',sep='\t',index=False,float_format='%.10g')
def fdr(d,by):
 d['q']=d.groupby(by).p.transform(lambda p:stats.false_discovery_control(p))
 return d
def input_data():
 m=meta(src/'GSE73661.txt.gz')
 m.columns=['title','person','visit','arm','mayo','tissue']
 f=m[~m.arm.isin(['CO','IFX'])].copy()
 f['mayo']=f.mayo.astype(int)
 f=f[f.visit.isin(['W0','W6','W12','W52'])].copy()
 f['visit']=f.visit.replace({'W6':'Early','W12':'Early'})
 assert not f.duplicated(['person','visit']).any() and f.person.nunique()==44
 g=pd.read_table(R/'HiMOHub_phase3_final/bulk/array_map.tsv.gz',dtype=str)
 g=g[g.platform=='GPL6244'].drop_duplicates()
 g=g[~g.feature.duplicated(False)].set_index('feature').symbol
 a=mat(src/'GSE73661.txt.gz');a.index=a.index.astype(str)
 a=a.groupby(g).median().T
 yield 'GSE73661',f,a.loc[f.index]
 m=meta(src/'GSE150961_series_matrix.txt.gz')
 m.columns=['title','person','sex','age','visit','therapy','colectomy','disease']
 m['visit']=m.visit.map({'Baseline':'W0','52wk FU':'W52'})
 m['colectomy']=m.colectomy.astype(int)
 assert m.visit.notna().all() and not m.duplicated(['person','visit']).any()
 assert m.groupby('person')[['age','sex','therapy','colectomy']].nunique().max().max()==1
 a=pd.read_table(src/'GSE150961_Raw_Counts.txt.gz')
 assert a.shape[1]==418 and (a>=0).all().all()
 a=np.log2(a.groupby(level=0).sum().div(a.sum())*1e6+0.5).T
 a=a.loc[m.title.str.split().str[0]]
 assert a.index.is_unique
 a.index=m.index
 yield 'GSE150961',m,a
def z(df,idx):
 return (df-df.loc[idx].mean())/df.loc[idx].std(ddof=0)
def norm_scores():
 d=pd.read_table(V/'core28/public/Transfer28_matchedgenes.tsv').set_index('program')
 G={'IFN':d.loc['IFN response','genes'].split('|'),'S100':d.loc['S100 response','genes'].split('|'),'A8/A9':['S100A8','S100A9']}
 if full:
  from biology29.base import G as V29
  G.update(V29)
 data=list(input_data())
 coverage=[];panel={}
 for key,gl in G.items():
  avail=set.intersection(set(gl),*(set(a.columns) for _,m,a in data))
  panel[key]=sorted(avail)
  assert len(avail)>=0.8*len(gl)
  for s,m,a in data:
   coverage.append([s,key,len(gl),len(set(gl)&set(a.columns)),len(avail),'|'.join(sorted(avail)),'|'.join(sorted(set(gl)-avail)) or '-'])
 save(pd.DataFrame(coverage,columns='study panel requested available used genes omitted'.split()),'genes')
 frames={}
 for s,m,a in data:
  ref=m.visit=='W0'
  U=pd.DataFrame({k:z(a[g],ref).mean(axis=1,skipna=False) for k,g in panel.items()})
  Q=z(U,ref)
  assert np.isfinite(Q).all().all()
  for k in ['S100','A8/A9']:Q[k+' minus IFN']=Q[k]-Q.IFN
  frames[s]=m.join(Q)
 pd.to_pickle(frames,P/'longitudinal.pkl')
 return frames,list(Q.columns)
def run():
 frames,k=norm_scores(); summaries=[];paired=[]; assoc=[];between=[]; timing=[]
 for s,g in frames.items():
  a=g[g.visit=='W0'].set_index('person')
  b=g[g.visit=='W52'].set_index('person')
  b=b.loc[b.index.intersection(a.index)]
  delta=b[k]-a.loc[b.index,k]
  snippets={'All pairs':delta}
  if s=='GSE73661':
   c=g[g.visit=='Early'].set_index('person')
   assert len(c)==43 and len(c.index.intersection(b.index))==18
   for key,sel in [('Mayo 0-1',b.mayo<=1),('Mayo 2-3',b.mayo>=2),('Mayo 0',b.mayo.eq(0))]:snippets[key]=delta.loc[sel]
   early=c.loc[c.index.intersection(b.index),'mayo']
   for low in [True,False]:
    m=b.loc[early.index[(early<=1).eq(low)],'mayo']
    timing.append([s,'W6/12','Mayo 0-1' if low else 'Mayo 2-3','W52',len(m),m.le(1).sum(),m.ge(2).sum()])
   for v in k:
    x,y=snippets['Mayo 0-1'][v],snippets['Mayo 2-3'][v]
    fit=stats.ttest_ind(x,y,equal_var=False);ci=fit.confidence_interval()
    between.append([s,v,len(x),len(y),x.mean()-y.mean(),ci.low,ci.high,fit.pvalue])
  summaries.append([s,len(a),len(g[g.visit=='W52']),len(b),int(a.colectomy.sum()) if 'colectomy' in a else 'NA'])
  for group,l in snippets.items():
   for v in k:
    fit=stats.ttest_1samp(l[v],0);ci=fit.confidence_interval()
    paired.append([s,group,v,len(l),l[v].mean(),ci.low,ci.high,fit.pvalue,stats.wilcoxon(l[v]).pvalue])
  if s=='GSE150961':
   adj=pd.DataFrame({'Older':a.age.astype(float),'Male':a.sex.eq('M').astype(float),'IV':a.therapy.eq('CS-IV').astype(float)})
   for lab,cc in [('Crude',[]),('Age, sex and IV',['Older','Male','IV'])]:
    for v in k[:3]:
     X=sm.add_constant(a[[v]].join(adj[cc]))
     fit=sm.Logit(a.colectomy,X).fit(disp=0)
     assert fit.mle_retvals['converged']
     assoc.append([s,lab,v,len(a),a.colectomy.sum(),*np.exp([fit.params[v],*fit.conf_int().loc[v]]),fit.pvalues[v]])
 save(pd.DataFrame(summaries,columns='study baseline week52 paired colectomies'.split()),'longitudinal')
 save(pd.DataFrame(timing,columns='study visit state outcome available mayo01 mayo23'.split()),'early')
 for name,values,col in [('change',paired,'study group panel n delta lo hi p signed_rank_p'),('contrast',between,'study panel improved active difference lo hi p'),('colectomy',assoc,'study model panel n events odds_ratio lo hi p')]:
  d=pd.DataFrame(values,columns=col.split())
  d['q']=stats.false_discovery_control(d.p)
  print(d.round(4).to_string(index=False));save(d,name)
if __name__=='__main__':run()
