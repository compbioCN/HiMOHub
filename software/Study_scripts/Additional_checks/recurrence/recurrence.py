"""Replay the two recurrence families from summary effect estimates, without participant data."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control
O=Path(__file__).resolve().parent

def sided(t):
    t=t.copy()
    t['up']=np.where(t.effect>0,t.p/2,1-t.p/2)
    t['down']=np.where(t.effect<0,t.p/2,1-t.p/2)
    return t

def partial(frame,keys,level,r):
    # Within group Bonferroni, then across groups use the r-th order statistic.
    by=frame.groupby(keys+[level])[['up','down']]
    unit=by.min().mul(by.size(),axis=0).clip(upper=1).reset_index()
    grp=unit.groupby(keys)
    m=grp.size()
    cols={'n_'+level:m}
    for name in ('up','down'):
        kth=grp[name].agg(lambda x:np.sort(x)[r-1] if len(x)>=r else 1)
        cols[name+'_'+level]=(kth*(m-r+1)).where(m>=r,1).clip(upper=1)
    return pd.DataFrame(cols)

def both(df):
    for col in ('up','down'):
        df[col]=df.filter(regex='^'+col+'_').max(axis=1)
    df['direction']=np.where(df.up<df.down,'higher','lower')
    df['p']=(2*df[['up','down']].min(axis=1)).clip(upper=1)
    df['q']=false_discovery_control(df.p)
    return df.reset_index().sort_values(['p','family'])

def cells():
    y=sided(pd.read_table(O/'cells.tsv',dtype={'dx':str}))
    z=pd.concat([partial(y,['family','cluster'],k,2) for k in ['dx','block']],axis=1)
    return both(z.loc[(z.n_dx>=2)&(z.n_block>=2)].copy())

def bulk():
    y=sided(pd.read_table(O/'bulk.tsv',dtype={'dx':str,'idx':str}))
    ids=['family','dx','site','anatomy']
    y=y.sort_values(['size','idx'],ascending=[False,True]).drop_duplicates(ids+['block'])
    src=partial(y,ids,'block',2).query('n_block>=2').reset_index()
    src['system']=src.dx.str[:2]
    src=src.rename(columns={'up_block':'up','down_block':'down'})
    return both(pd.concat([partial(src,['family'],key,r)for key,r in [('dx',3),('system',3),('anatomy',2)]],axis=1))

if __name__=='__main__':
    for name,df in [('cell_tests',cells()),('bulk_tests',bulk())]:
        print(name,len(df),int((df.q<.05).sum()))
        df.to_csv(O/(name+'.tsv'),sep='\t',index=False,float_format='%.12g')
