from clinical import *
def compare():
 x=pd.read_table(O/'bulk_context_sources.tsv',dtype={'dx':str})
 x=x[x.use]
 tab=[]
 for (i,j,metric),v in x.groupby(['first','second','metric']):
  cohorts=[(k,a) for k,a in v.groupby(['dx','disease','site']) if len(a)>=4]
  for (k,a),(l,b) in itertools.combinations(cohorts,2):
   w=set(a.block)&set(b.block); a1=a[~a.block.isin(w)];b1=b[~b.block.isin(w)]
   if min(len(a1),len(b1))<4:continue
   test=st.ttest_ind(a1.effect,b1.effect,equal_var=False)
   tab.append([i,j,metric,*k,*l,len(a1),len(b1),len(w),a1.effect.mean()-b1.effect.mean(),*test.confidence_interval(),test.pvalue])
 t=pd.DataFrame(tab,columns='first second metric dxA diseaseA siteA dxB diseaseB siteB sourcesA sourcesB common_excluded delta low high p'.split())
 t['q']=bh(t.p);save(t,'bulk_head_to_head')
 print(t.groupby('metric').q.agg(['size',lambda x:(x<.05).sum()]))
 print(t[(t.metric=='bias')&(t.q<.05)][['first','second','dxA','siteA','dxB','siteB','delta','q']].sort_values('q').head(12).round(4).to_string(index=False))
def timeline():
 d,y=pd.read_pickle(P/'day3.pkl')
 g=pd.read_pickle(B/'private/data.pkl')[2]['GEO/GSE80060']
 assert g[y.columns].corrwith(y.loc[g.index],axis=0).min()>.999999
 assert (d.groupby('id').treatment.nunique()==1).all()
 assert d.groupby('id').acr.nunique().max()==1
 base=d[d.baseline]
 def standard(x):return (x-x.loc[base.index].mean())/x.loc[base.index].std(ddof=0)
 tab=[]
 for i,j in selected:
  x0,x1=[standard(y[[k for k in sc.G[a] if k in y]].mean(1))for a in (i,j)]
  for term,x in [('bias',standard(x0-x1)),('intensity',standard(x0+x1))]:
   h=d.assign(score=x).pivot(index='id',columns='visit',values='score').dropna()
   p=base.set_index('id').loc[h.index]
   diff=h.Day3-h.Day1_BL
   treat=p.treatment.eq('Canakinumab')
   for kind,mask in [('Canakinumab',treat),('Placebo',~treat)]:
    t=diff.loc[mask]
    tab.append([names[i],names[j],term,kind,len(t),*infer(t)[1:]])
   fit=model(h.Day3,treat.astype(float).to_frame('active'),h[['Day1_BL']])[0]
   tab.append([names[i],names[j],term,'Adjusted group contrast',len(h),*fit[1:]])
 t=pd.DataFrame(tab,columns='first second metric group n beta low high p'.split())
 t['q']=bh(t.p);save(t,'early_treatment')
 print(t[t['group'].eq('Adjusted group contrast')].round(5).to_string(index=False))
if __name__=='__main__':compare();timeline()
