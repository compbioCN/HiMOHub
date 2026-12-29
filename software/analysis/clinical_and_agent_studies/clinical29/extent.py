"""Cross-sectional burden in the observed biopsy panel. Conditional on at least one involved site."""
from bridge import *
def test(d,study,meta,cols):
 d=d[d.n.ge(2)&d.active.ge(1)].copy()
 d['multi']=d.active.ge(2).astype(float)
 rows=[]
 for cov,label in [(['n'],'Site count'),(['n']+cols,'Adjusted')]:
  m=sm.add_constant(d[['multi']+cov].astype(float))
  assert np.linalg.matrix_rank(m)==m.shape[1]
  for k in [*G,"S100 minus IFN"]:
   d["S100 minus IFN"]=d.S100-d.IFN
   fit=sm.OLS(d[k],m).fit(cov_type='HC3',use_t=True)
   rows.append([study,label,k,len(d),int(d.multi.sum()),fit.params.multi,*fit.conf_int().loc['multi'],fit.pvalues.multi])
 return rows
def run():
 t,s=pd.read_pickle(P/'profiles.pkl')
 d=s.groupby('pid').agg(n=('site','size'),active=('case','sum'),peak=('nancy','max'),age=('study_eligibility_age_at_endo','first'),sex=('demographics_gender','first'),dx=('dx','first'),ileal=('ileal','max'))
 ref=pd.read_pickle(V/'clinical28/private/inputs.pkl')[2]
 ids=ref.loc[ref.groupby('pid').nancy.transform('count').eq(0),'pid']
 en=pd.read_table(R/'reference_atlas/core/ensembl.tsv').drop_duplicates('gene',keep=False).set_index('gene').id
 a=counts(V/'clinical28/private/GSE186507_MSCCR_Blood_counts.txt.gz',{en[k]:k for g in G.values() for k in g})
 a.index=a.index.str.extract(r'^MSCCR_reGRID_([0-9]+)$',expand=False)
 refi=a.index.isin(ids)
 for k,g in G.items():
  d[k]=z(z(a[g],refi).mean(1),refi).loc[d.index]
 d['female']=d.sex.eq('Female');d['uc']=d.dx.eq('UC')
 d['peak3']=d.peak.eq(3);d['peak4']=d.peak.eq(4)
 rows=test(d,'MSCCR',None,['female','uc','peak3','peak4','age','ileal'])
 # Paired independent Crohn profiles at the induction assessment.
 m=pd.read_pickle(R/'tissue_niches/holdout/data/cd.pkl')[-1]
 u=m[(m.tissue=='blood')&(m.week==6)]
 assert len(u)==u.who.nunique()==197
 d=pd.read_pickle(P/'cd.pkl')['100833']
 d=d[d.week==6].copy()
 d['ileal']=d.site.str.contains('Ileum')
 d=d.groupby('who').agg(n=('site','size'),active=('score','sum'),ileal=('ileal','max'),ind=('ind','first'))
 am=pd.read_table(R/'study_harmonization/bulk/array_map.tsv.gz',dtype=str)
 mp=am[(am.platform=='GPL13158')&am.symbol.isin(sum(G.values(),[]))].set_index('feature').symbol
 x=extract.read('100833',mp).loc[u.index]
 x.index=u.who
 y=z(pd.DataFrame({k:z(x[x.columns.intersection(v)],x.index).mean(axis=1,skipna=False)for k,v in G.items()}),x.index)
 d=d.join(y,how='inner')
 rows+=test(d,'GSE100833',None,['ileal','ind'])
 out=pd.DataFrame(rows,columns='study model panel people multiple beta lo hi p'.split())
 out['q']=stats.false_discovery_control(out.p);save(out,'extent')
 print(out.to_string(index=False))
if __name__=='__main__':run()
