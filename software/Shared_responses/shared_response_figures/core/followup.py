"""Exploratory clinical follow-up of peripheral IFN/ICAM1 contrast, GSE80060."""
from clinical import *
import gzip,json
project='GEO/GSE80060'
def extract():
 m=pd.read_table(R/'source_registry/tables/geo_samples.tsv.gz',usecols=['sample_id','project','characteristics_json'],dtype=str,keep_default_na=False)
 m=m[m.project==project]
 d=pd.DataFrame([dict(x.split(': ',1) for x in json.loads(c) if ': 'in x)for c in m.characteristics_json],index=m.sample_id)
 d=d.rename(columns={'subject id':'id','acr response at day 15':'acr'})
 d=d[d.treatment!='none'].copy()
 d['acr']=pd.to_numeric(d.acr,errors='coerce')
 assert not d.duplicated(['id','visit']).any()
 print(d.groupby(['treatment','visit']).acr.agg(['size','count','mean']))
 print(pd.crosstab(d.id,d.treatment).gt(0).sum(1).value_counts())
 f=pd.read_table(R/'source_registry/tables/file_index.tsv',usecols=['name','original_path'])
 path=f.loc[f.name.eq('GSE80060_series_matrix.txt.gz'),'original_path'].item()
 keep=sorted(set(sum([sc.G[k]for k in set(sum(([i,j] for i,j in selected),[]))],[])))
 maps=pd.read_table(R/'study_harmonization/bulk/array_map.tsv.gz',dtype=str)
 mp=maps[(maps.platform=='GPL570')&maps.symbol.isin(keep)].set_index('feature').symbol
 assert mp.index.is_unique
 with gzip.open(path,'rt')as stream:
  for line in stream:
   if line.startswith('!series_matrix_table_begin'):break
  a=pd.read_table(stream,index_col=0,comment='!')
 a.index=a.index.astype(str)
 print(a.shape,a.values.min(),a.values.max())
 y=np.log2(a+1).groupby(mp).median().T.loc[d.index]
 d['baseline']=d.visit=='Day1_BL';base=d[d.baseline]
 y=(y-y.loc[base.index].mean())/y.loc[base.index].std(ddof=0)
 g=pd.read_pickle(B/'private/data.pkl')[2][project]
 assert set(g.index)==set(base.index)
 print('corr',g[y.columns].corrwith(y.loc[g.index],axis=0).describe())
 pd.to_pickle((d,y),P/'day3.pkl')
if __name__=='__main__':extract()
