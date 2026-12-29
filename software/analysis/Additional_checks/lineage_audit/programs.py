"""Describe the atlas dictionary's six inflammation programs. Requires source means only."""
from pathlib import Path
import pandas as pd
from scipy import stats as st
O=Path(__file__).resolve().parent
full=pd.read_table(O/'transfer_all_sources.tsv').query("analysis=='All eligible'")
keys=['PF036','PF004','PF001','PF016','PF075','PF011']
sub=full[full.family.isin(keys)].copy()
assert len(sub)==43*6 and sub.block.nunique()==43
assert (sub.groupby('block').family.nunique()==6).all()
rows=[]
for (fold,fam),z in sub.groupby(['fold','family']):
 c=st.t.interval(.95,df=len(z)-1,loc=z.M_share.mean(),scale=st.sem(z.M_share))
 rows.append(dict(fold=fold,program=z.program.iloc[0],family=fam,sources=len(z),donor_codes=z.n.sum(),mean=z.M_share.mean(),L=c[0],H=c[1]))
res=pd.DataFrame(rows).sort_values(['fold','mean'])
res['rank']=res.groupby('fold')['mean'].rank().astype(int)
res.to_csv(O/'inflammation_six.tsv',sep='\t',index=False,float_format='%.11g')
print(res.to_string(index=False))
