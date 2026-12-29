"""Reconstruct the plotted recurrence statistics from aggregate fits and check Fig3.xlsx."""
from pathlib import Path
import sys
import pandas as pd
import numpy as np
from scipy import stats
import recurrence
O=Path(__file__).resolve().parent
X=pd.ExcelFile(sys.argv[1])
def tab(sheet):
    return X.parse(sheet,dtype={'dx':str,'idx':str})
def check(sheet,fit,keys,cols,subset=False):
    frame=tab(sheet)
    checked=frame.merge(fit,on=keys,validate='1:1',suffixes=('_file','_fit'))
    assert len(checked)==len(frame) and (subset or len(checked)==len(fit)),(sheet,len(checked),len(frame),len(fit))
    for k in cols:
        np.testing.assert_allclose(checked[k+'_file'],checked[k+'_fit'],rtol=2e-7,atol=1e-13,err_msg=sheet+' / '+k)
    print(sheet,len(checked),'rows passed',flush=True)
cells=recurrence.cells()
bulk=recurrence.bulk()
check('A cell recurrence',cells,['family','cluster'],['n_dx','n_block','p','q'])
check('C bulk recurrence',bulk,['family'],['n_dx','n_system','n_anatomy','p','q'])
fits=pd.read_table(O/'all_cell_fits.tsv',dtype={'dx':str})
assert len(fits)==14911
fits['q']=stats.false_discovery_control(fits.p)
keys=['stratum','block','dx','family','cluster']
for name in ['A cell models','B donor contrasts']:
    check(name,fits,keys,['effect','p','q','lo','hi'],True)
check('A cell models',fits.merge(cells.query('q < 0.05')[['family','cluster','q']].rename(columns={'q':'recurrence_q'})),keys,['recurrence_q'])
def largest(x,k):
    return x.sort_values(['size','idx'],ascending=[False,True]).drop_duplicates(k+['block'])
keys=['dx','site']
raw=pd.read_table(O/'bulk.tsv',dtype={'dx':str,'idx':str})
v=largest(raw,['family']+keys)
check('C bulk models',v,['family','block','idx',*keys],['effect','p'],True)
summaries=[]
for (f,dx,site),g in v.groupby(['family',*keys]):
    n=len(g)
    if n<2: continue
    up=np.where(g.effect>0,g.p/2,1-g.p/2)
    down=np.where(g.effect<0,g.p/2,1-g.p/2)
    p=min(1,2*(n-1)*min(np.sort(up)[1],np.sort(down)[1]))
    summaries.append([f,dx,site,n,g.effect.median(),p])
z=pd.DataFrame(summaries,columns='family dx site n median p'.split())
z['q']=stats.false_discovery_control(z.p)
check('C site tests',z,['family',*keys],['n','median','p','q'])
check('C bulk median',z,['family',*keys],['n','median','p','q'],True)
u=pd.read_table(O/'two_program_fits.tsv',dtype={'dx':str,'idx':str})
pairs=u.pivot(index=['kind','dx','site','project','block','idx','size'],columns='family',values='effect').dropna().reset_index().rename(columns={'PF004':'IFN','PF011':'S100'})
pairs=largest(pairs,['kind']+keys)
pairs['delta']=pairs.IFN-pairs.S100
check('DE all source effects',pairs,['kind','block','idx',*keys],['IFN','S100','delta'])
check('E plotted effects',pairs,['kind','block','idx',*keys],['IFN','S100','delta'],True)
out=[]
for ix,g in pairs.groupby(['kind',*keys]):
    if len(g)<3:continue
    t=stats.ttest_1samp(g.delta,0)
    out.append([*ix,len(g),sum(g.delta>0),g.delta.mean(),*t.confidence_interval(),t.pvalue])
z=pd.DataFrame(out,columns='kind dx site sources positive mean lo hi p'.split())
z['q']=z.groupby('kind').p.transform(lambda x:stats.false_discovery_control(x))
for name in ['DE tests','D full contrasts']:
    check(name,z,['kind',*keys],['sources','mean','lo','hi','p','q'],name.startswith('D '))
