from pathlib import Path
import pandas as pd, numpy as np
from scipy import stats as st
D=Path(__file__).resolve().parent
W=D.parent
R=W.parent
P=D/'private'
O=D/'public'
V=R/'response_endotypes'
M=V/'modules28'
def read(p):return pd.read_table(p,keep_default_na=False,dtype={'diagnosis_code':str,'donor':str,'unit':str})
def release(u,tag):
 d=pd.DataFrame(u);assert d.shape[0]>0
 assert not {'pid','subject','who','uid','donor','unit','sample_id','sample'}.intersection(d.columns)
 d.to_csv(O/('Inflammation29_'+tag+'.tsv'),sep='\t',index=False,float_format='%.10g')
 return d
def out(tag):
 return pd.read_table(O/('Inflammation29_'+tag+'.tsv'))
def bh(df,p='p',q='q'):df[q]=st.false_discovery_control(df[p]);return df
def avg(x):
 x=np.asarray(x);t=st.ttest_1samp(x,0)
 return dict(estimate=x.mean(),lo=t.confidence_interval().low,hi=t.confidence_interval().high,p=t.pvalue)
g=read(R/'cellular_landscape/landscape/catalog.tsv').set_index('signature').genes
l1=g.loc['PF004'].split('|')
l2=g.loc['PF011'].split('|')
assert set(l1)&set(l2)=={'ANKRD22'}
G={'IFN':[z for z in l1 if z!='ANKRD22'],'S100':[z for z in l2 if z not in {'ANKRD22','UTY'}]}
assert len(G['IFN'])==29 and len(G['S100'])==28
genes=sum(G.values(),[])
def gate():
 q=R/'reference_atlas/release/analysis_rows.npy';z=R/'program_discovery/discovery/population/archive_row.npy'
 a=np.load(q,mmap_mode='r')
 assert len(a)==23031807 and np.array_equal(a,np.load(z,mmap_mode='r'))
gate()
