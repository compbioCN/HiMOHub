"""Recalculate all exploratory group comparisons from the supplied source tables."""
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats as st
O=Path(__file__).resolve().parent
def summary(vals,label,name,n):
 h=vals.dropna().values
 out=dict(stratum=label,contrast=name,source_count=len(h),donor_codes=n,higher=int((h>0).sum()),mean_pp=h.mean(),minimum_pp=h.min(),maximum_pp=h.max())
 if len(h)>=3:
  t=st.ttest_1samp(h,0)
  out.update(L=t.confidence_interval().low,H=t.confidence_interval().high,P=t.pvalue)
 return out
def save(z,key):
 z.to_csv(O/(key+'.tsv'),sep='\t',index=False,float_format='%.11g')
def main():
 src,srcdx,rc=[pd.read_table(O/(name+'.tsv')) for name in ['source','case_diagnosis','case_control']]
 q=[]
 for key,frame in [('All',src),*src.groupby('fold'),*src.groupby('region'),*src.groupby('partner'),*srcdx.groupby('dx'),*rc.groupby('reference_class')]:
  for k in ['triplet','pair']:
   assert frame.block.nunique()==len(frame)
   q.append(summary(frame[k],key,k,frame['n'if k=='triplet'else'n_pair'].sum()))
 for k in ['triplet','pair']:
  w=rc.pivot(index='block',columns='reference_class',values=k).dropna()
  z=rc[rc.block.isin(w.index)]
  q.append(summary(w['case']-w.control,'Case minus control',k,z['n'if k=='triplet'else'n_pair'].sum()))
  for nm in ('case','control'):
   q.append(summary(w[nm],'Within-source '+nm,k,z[z.reference_class.eq(nm)]['n'if k=='triplet'else'n_pair'].sum()))
 q=pd.DataFrame(q)
 ok=q.P.notna();q.loc[ok,'q']=st.false_discovery_control(q.loc[ok,'P'])
 save(q,'summary');print(q.to_string(index=False))
if __name__=='__main__':main()
