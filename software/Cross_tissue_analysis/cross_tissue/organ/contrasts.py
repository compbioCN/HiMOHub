"""Paired contrasts and conditional program sensitivity on the published aggregates."""
import numpy as np,pandas as pd
from scipy.stats import norm,false_discovery_control
from test_transfer import D,s,groups,save
from support import program_tests
du=pd.read_table(D/'transfer_deletions.tsv')
raw=pd.read_table(D/'transfer.tsv')
r=[]
for mode in ['main','reverse','no_epithelium','merge_names']:
    subset=du.loc[du['mode']==mode]
    for metric in ['attenuation','remaining','error_reduction']:
        e=raw.loc[(raw['mode']==mode)&(raw.statistic==metric)].set_index('lineage').value
        uu=subset.pivot(index='omit',columns='lineage',values=metric).reindex(s.source)
        for a,b in [('Epithelial','T'),('Epithelial','MonoMac'),('T','MonoMac')]:
            d=e[a]-e[b]
            z=(uu[a]-uu[b]).to_numpy()
            se=np.sqrt(sum(np.var(z[g])*(len(g)-1) for g in groups.values()))
            r.append([mode,metric,a,b,d,se,d-1.96*se,d+1.96*se,2*norm.sf(abs(d/se))])
u=pd.DataFrame(r,columns='mode statistic first second difference se lo hi p'.split())
u['q36']=false_discovery_control(u.p)
save(u,'transfer_contrasts')
print(u[u['mode']=='main'].to_string(index=False))
d=[]
for threshold in (1,10,30):
    for tol in (.05,.10,.20):
        for panel in ('Matched','Additional'):
            for g in ('T','MonoMac'):
                d.extend([[threshold,tol]+r for r in program_tests(g,panel,tol,threshold)])
df=pd.DataFrame(d,columns='minimum_profiles minimum_mass panel lineage left right program sources_left sources_right pairs observed common se lo hi p'.split())
df['q_all']=false_discovery_control(df.p)
save(df,'thresholds')
print(df.shape)
print(df[((df.program=='ADAM12 / IL23R')&(df.lineage=='T'))|((df.program=='S100 response')&(df.lineage=='MonoMac'))].groupby(['lineage','left','right']).common.agg(['size','min','max']))
