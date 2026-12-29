"""Replay the anatomical and diagnosis exclusion comparison from source means. No patient data are required."""
from pathlib import Path
import pandas as pd
from scipy import stats as st
O=Path(__file__).resolve().parent
def save(df,key):
 df.to_csv(O/(key+'.tsv'),sep='\t',index=False,float_format='%.11g')
def run():
 m=pd.read_table(O/'source_labels.tsv',dtype=str,keep_default_na=False)
 a=pd.read_table(O/'transfer_all_sources.tsv')
 assert not a.duplicated(['analysis','block','family']).any()
 assert len(m)==m.block.nunique()==44 and m.registry_codes.ne('').all()
 code={r.block:set(r.registry_codes.split('|'))|set(r.sample_diagnoses.split('|'))-{''}for r in m.itertuples()}
 obs=[]; details=[]
 for (k,blk),v in a.loc[a.fold.eq('Held out')].groupby(['analysis','block']):
  region=v.region.iloc[0]
  fit=a[a.analysis.eq(k)&a.fold.eq('Discovery')&a.region.ne(region)]
  for subset in ['Anatomy','Anatomy and registry labels']:
   use=fit if subset=='Anatomy'else fit[fit.block.map(lambda b:code[blk].isdisjoint(code[b]))]
   if subset!='Anatomy':assert all(code[blk].isdisjoint(code[c])for c in use.block)
   assert blk not in set(use.block) and region not in set(use.region)
   pred=use.groupby('family').agg(discovery_sources=('M_share','size'),mean_discovery=('M_share','mean')).query('discovery_sources>=4')
   vv=v.merge(pred,left_on='family',right_index=True,validate='1:1')
   if len(vv)<8:continue
   rho=st.spearmanr(vv.mean_discovery,vv.M_share).statistic
   obs.append(dict(exclusions=subset,analysis=k,source=v.source.iloc[0],block=blk,region=region,study_labels='|'.join(sorted(code[blk])),fit_sources=use.block.nunique(),programs=len(vv),rho=rho))
   details.append(vv.assign(exclusions=subset))
 d=pd.DataFrame(obs);g=pd.concat(details)
 sm=[]
 for (subset,k),v in d.groupby(['exclusions','analysis']):
  r=v.rho.values
  hit=(r>0).sum()
  t=g[g.exclusions.eq(subset)&g.analysis.eq(k)]
  sm.append(dict(exclusions=subset,analysis=k,n_eligible=t.family.nunique(),min_programs=v.programs.min(),max_programs=v.programs.max(),positive=hit,n=len(v),median=v.rho.median(),min=r.min(),max=r.max(),p=st.binomtest(hit,len(r),.5).pvalue))
 result=pd.DataFrame(sm)
 result['q']=st.false_discovery_control(result.p)
 print(result.to_string(index=False))
 save(d,'rank_transfer');save(result,'rank_summary')
 print(d.query("analysis=='All eligible' and exclusions!='Anatomy'").to_string(index=False))
if __name__=='__main__':run()
