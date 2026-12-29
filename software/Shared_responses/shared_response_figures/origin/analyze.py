"""Test reversals of raw paired lineage mean differences in independent sources, plus validation."""
import numpy as np,pandas as pd
from scipy import stats
from pathlib import Path
D=Path(__file__).resolve().parent
def save(df,name):
    df.to_csv(D/(name+'.tsv'),sep='\t',index=False,float_format='%.12g')
def load(t):return pd.read_table(D/(t+'.tsv'))
def bh(x):return stats.false_discovery_control(np.nan_to_num(x,nan=1))
def opposite(x,y):
    # signs in a compartment can be zero only with a null effect
    u=x.to_numpy();v=y.to_numpy()
    return np.where(np.sign(u)*np.sign(v)<0,1,0)
def test(q,col,minn):
    u=q.dropna(subset=col).copy()
    u['positive']=(u[col]>0).astype(int)
    w=u.groupby(['left','right','program','area']).agg(donors=('donors','sum'),n=('source','size'),mean=(col,'mean'),std=(col,'std'),positive=('positive','sum'),median=(col,'median'),low=(col,'min'),high=(col,'max')).reset_index()
    ok=(w.n>=minn)&(w['std']>0)
    w['se']=w['std']/np.sqrt(w.n)
    w['p']=np.where(ok,2*stats.t.sf(abs(w['mean']/w.se),w.n-1),np.nan)
    w['lower']=np.where(ok,w['mean']-stats.t.ppf(.975,w.n-1)*w.se,np.nan)
    w['upper']=np.where(ok,w['mean']+stats.t.ppf(.975,w.n-1)*w.se,np.nan)
    w['loo']=np.where(ok,(w['mean']*w.n-np.where(w['mean']>0,w.high,w.low))/(w.n-1),np.nan)
    g=w.set_index(['left','right','program','area']).unstack('area')
    g.columns=[f'{j.lower()}_{i}'for i,j in g.columns]
    g=g.reset_index()
    g['reversal']=opposite(g.blood_mean,g.tissue_mean).astype(bool)
    g['change']=g.tissue_mean-g.blood_mean
    g['eligible']=g.blood_p.notna()&g.tissue_p.notna()
    g['p_rev']=np.where(g.eligible,np.where(g.reversal,np.maximum(g.blood_p,g.tissue_p),1.),np.nan)
    v,w=g.blood_se**2,g.tissue_se**2
    df=(v+w)**2/(v**2/(g.blood_n-1)+w**2/(g.tissue_n-1))
    r=stats.t.ppf(.975,df)*np.sqrt(v+w)
    g['p_change']=np.where(g.eligible,2*stats.t.sf(abs(g.change/np.sqrt(v+w)),df),np.nan)
    g['lo']=np.where(g.eligible,g.change-r,np.nan)
    g['hi']=np.where(g.eligible,g.change+r,np.nan)
    for k in ['change','rev']:
        g['q_'+k]=np.nan
        g.loc[g.eligible,'q_'+k]=bh(g.loc[g.eligible,'p_'+k])
    return g.sort_values('p_rev')
if __name__=='__main__':
    U=load('source_scores');V=load('source_key')
    ids=['left','right','program']
    U=U.merge(V[['source','in_discovery']],validate='m:1',on='source')
    A=U[U.status=='Combined']
    out=test(A,'diff',8)
    s=out[out.q_rev<.05]
    print(f'Eligible: {out.eligible.sum()}, reversed: {len(s)}, change: {(out.q_change<.05).sum()}')
    print(out.groupby(['left','right'])[['blood_n','tissue_n','eligible']].max().to_string())
    print(out[ids+['blood_mean','tissue_mean','blood_positive','tissue_positive','blood_n','tissue_n','q_rev','q_change']].head(25).to_string(index=False))
    save(out,'reversal')
    for sub,g,col in [('ranks',A,'rank_diff'),('outside',A[~A.in_discovery],'diff'),('case',U[U.status=='case'],'diff'),('control',U[U.status=='control'],'diff')]:
        save(test(g,col,4),sub)
    P=load('paired_scores')
    P['p_rev']=np.where(P.blood_diff*P.tissue_diff<0,np.maximum(P.blood_p,P.tissue_p),1.)
    for fn in ['p_rev','change_p']:P[fn.replace('p','q')]=bh(P[fn])
    save(P,'paired_check')
    st=A[A.area=='Tissue'].groupby(ids+['site']).agg(mean=('diff','mean'),positive=('diff',lambda x:(x>0).sum()),sources=('source','size'),donors=('donors','sum')).reset_index()
    save(st,'settings')
    print(P.groupby(['site','source']).pairs.max())
