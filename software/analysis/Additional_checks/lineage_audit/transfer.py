"""Exploratory Extended Data Fig. 5 extension. Train a ranking of programs by their M:T allocation without any discovery sources from the query anatomical group. Test per source in the existing holdout. Signed tests use only study sources as replication units."""
from audit import *
from collections import Counter
mask={'UTY','USP9Y','ZFY','TTTY14','TBL1Y','RPS4Y1','DDX3Y','XIST','PRKY','TXLNGY','TSIX','NLGN4Y','KDM5D','EIF1AY','TTTY10','LINC00278'}
f=pd.read_table(R/'program_families/atlas/families.tsv')
meta=pd.read_table(R/'cellular_landscape/landscape/catalog.tsv').set_index('signature')
assert len(f)==85 and f.sex_flag.sum()==3
panels={r.family:[g for g in r.genes.split('|') if g not in mask]for r in f.itertuples() if not r.sex_flag}
freq=Counter(g for panel in panels.values() for g in panel)
panels={k:v for k,v in panels.items() if len(v)>=6}
roster=pd.read_table(R/'response_endotypes/modules28/public/Module28_roster.tsv').query("fold!='Set aside'").copy()
roster['region']=roster.tissue.map({j:k for k,v in regions.items() for j in v})
print(roster[roster.region.isna()].tissue)
print(len(panels))
assert roster.region.notna().all()
assert roster.block.nunique()==len(roster)==44
def compute(tag,panels):
 rows=[]
 for i in roster.itertuples():
  q=p[p.block.eq(i.block)&p.project.eq(i.project)&p.tissue.eq(i.tissue)&p[i.partner].gt(0)].copy()
  assert len(q)==i.n and q.donor.nunique()==i.n
  ix=np.stack([x[x.lineage.eq(k)].reset_index().set_index('uid').loc[q.uid,'index'].values for k in ['T','MonoMac']],1)
  for k,panel in panels.items():
   if len(panel)<6:continue
   sub=Z[ix][:,:,[genes.index(g) for g in panel]]
   valid=np.isfinite(sub).sum(2)
   if valid.min()<.8*len(panel) or ((sub>0).sum(2)/valid).mean(0).min()<.1:continue
   scores=np.nanmean(sub,axis=2)
   den=scores.sum(1);keep=den>0
   if keep.sum()<max(.75*len(q),8):continue
   share=scores[keep,1]/den[keep]
   rows.append(dict(analysis=tag,source=i.source,project=i.project,block=i.block,tissue=i.tissue,region=i.region,fold=i.fold,n=keep.sum(),family=k,program=meta.loc[k,'name'],genes=len(panel),M_share=share.mean()))
 return pd.DataFrame(rows)
def evaluate(df):
 vals=[]; detail=[]
 for (tag,source),z in df[df.fold.eq('Held out')].groupby(['analysis','source']):
  region=z.region.iloc[0]
  fit=df[df.analysis.eq(tag)&df.fold.eq('Discovery')&df.region.ne(region)]
  assert not set(fit.block)&set(z.block) and region not in set(fit.region)
  base=fit.groupby('family').agg(n_discovery=('M_share','size'),mean_discovery=('M_share','mean')).query('n_discovery>=4')
  w=z.merge(base,left_on='family',right_index=True,validate='1:1')
  if len(w)<8:continue
  detail.append(w)
  rho=st.spearmanr(w.mean_discovery,w.M_share).statistic
  vals.append(dict(analysis=tag,source=source,region=region,project=z.project.iloc[0],tissue=z.tissue.iloc[0],n_programs=len(w),rho=rho))
 return pd.DataFrame(vals),pd.concat(detail)
def main():
 clean={k:[g for g in v if freq[g]==1] for k,v in panels.items() if k not in ('PF004','PF011')}
 data=pd.concat([compute('All eligible',panels),compute('Disjoint, excluding S100 and IFN',clean)])
 perf,detail=evaluate(data)
 save(data,'transfer_all_sources')
 save(perf,'transfer_by_source')
 save(detail,'transfer_matches')
 out=[]
 for k,v in perf.groupby('analysis'):
  r=v.rho.values
  obs=detail[detail.analysis.eq(k)]
  hit=(r>0).sum()
  out.append(dict(analysis=k,eligible_programs=obs.family.nunique(),min_programs=v.n_programs.min(),max_programs=v.n_programs.max(),positive=hit,n=len(v),median=np.median(r),min=np.min(r),max=np.max(r),P=st.binomtest(hit,len(r),.5).pvalue))
 summary=pd.DataFrame(out)
 summary['q']=st.false_discovery_control(summary.P)
 save(summary,'transfer_summary')
 print(summary.to_string(index=False))
 print(perf[['analysis','source','region','n_programs','rho']].to_string(index=False))
if __name__=='__main__':main()
