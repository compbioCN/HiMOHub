from pathlib import Path
import pandas as pd
import numpy as np
from scipy import stats as st
from statsmodels.stats.multitest import multipletests
from itertools import product
base=Path('../..')
ext=base/'assay_comparisons/extended'
gen=base/'assay_comparisons/genetics'
def read(p,**kw): return pd.read_table(p,**kw)
def save(df,name):
    df.to_csv(name+'.tsv'+('.gz' if len(df)>5000 else ''),sep='\t',index=False,float_format='%.10g')
def adjust(df,which='p'):
    f=df[which].notna()
    if f.any():df.loc[f,'q']=multipletests(df.loc[f,which],method='fdr_bh')[1]
    return df
mod=read(base/'response_endotypes/modules28/public/Module28_atlas.tsv').set_index('signature')
sets=mod.genes.str.split('|').to_dict()
names=mod.program_name.to_dict()
genes=sorted(set(sum(sets.values(),[])))
core=['PF004','PF011']
assert len(mod)==85 and len(genes)==1132
