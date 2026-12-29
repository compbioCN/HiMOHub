"""Omnibus heterogeneity. Study, tissue and diagnosis covary."""
from analyze import *
units=pd.read_table(P/'units.tsv').query("model=='Adjusted'")
comp=pd.read_table(P/'components.tsv')
data=pd.concat([units,comp]).query("group in ['lesion','disease']")
by=['kind','a','b'];results=[]
for k,x in data.groupby(by):
    gs={k:g.gap.dropna().to_numpy()for k,g in x.groupby('tissue') if g.gap.count()>=4 and g.gap.std()>0}
    if len(gs)<2:continue
    n=np.array([len(g)for g in gs.values()])
    m=np.array([g.mean()for g in gs.values()])
    v=np.array([g.var(ddof=1)for g in gs.values()])
    w=n/v
    t=len(n)
    b=(((1-w/w.sum())**2)/(n-1)).sum()
    F=(w*(m-np.average(m,weights=w))**2).sum()/(t-1)/(1+2*(t-2)*b/(t*t-1))
    d=(t*t-1)/(3*b)
    p=stats.f.sf(F,t-1,d)
    results.append([*k,t,n.sum(),F,t-1,d,p])
results=pd.DataFrame(results,columns=by+['tissues','units','F','df1','df2','p'])
results['q']=results.groupby('kind').p.transform(stats.false_discovery_control)
export(results,'Heterogeneity')
print(results.query("kind=='Component' and b=='Fibroblast'").round(8).to_string(index=False))
for k,x in results.groupby('kind'):
    print(k,len(x),sum(x.q<.05))
d=data.query("kind=='Component' and b=='Fibroblast' and a=='Matrix minus C1Q'")
contrasts=[]
for (a,h),(b,k) in itertools.combinations(d.groupby('tissue'),2):
    t=stats.ttest_ind(h.gap,k.gap,equal_var=False)
    lo,hi=t.confidence_interval()
    contrasts.append([a,b,len(h),len(k),h.gap.mean()-k.gap.mean(),lo,hi,t.pvalue])
x=pd.DataFrame(contrasts,columns='site1 site2 n1 n2 mean lo hi p'.split())
x['q']=stats.false_discovery_control(x.p)
export(x,'Component_contrasts')
print(x.nsmallest(4,'q').round(6).to_string(index=False))
