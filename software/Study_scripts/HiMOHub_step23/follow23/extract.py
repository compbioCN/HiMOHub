"""Rebuild common RNA panels in longitudinal bowel studies."""
from clinical22.inspect_meta import m,src,V
from pathlib import Path
import pandas as pd, numpy as np, gzip, json, csv
D=Path(__file__).resolve().parent;R=D.parents[1];W=R/'HiMOHub_step22'
P=D/'public';Q=D/'private'
panels={'IgG':'IGHG1','IgA':'IGHA1','C1Q':'C1QA C1QB C1QC','MNP':'TYROBP FCER1G CSF1R AIF1 LST1',
'Residency':'ITGAE CD69 CXCR6 ZNF683 ITGA1','T17':'IL17A IL17F IL23R CCL20 IL22','T cell':'CD3D CD3E CD3G CD247 CD2 CD7',
'Fibroblast inflammation':'IL6 CXCL1 CCL2 IL11 MMP3 CXCL8','Stroma':'COL1A1 COL1A2 DCN LUM COL3A1 COL6A1',
'Epithelial injury':'DUOX2 DUOXA2 LCN2 REG1A REG1B','Myeloid inflammation':'S100A8 S100A9 S100A12 IL1B FCN1 VCAN','IFN':'IFI44L OAS1 OAS3 IFIT1 IFIT3 ISG15 MX1 STAT1','CXCL':'CXCL9 CXCL10'}
panels={k:v.split() for k,v in panels.items()}
allg=set(sum(panels.values(),[]))
studies=['100833','112366','139179']
def read(code,mp):
 f=src[src.projects.eq('GEO/GSE'+code)].original_path.tolist();assert len(f)>=1
 if code!='139179':
  with gzip.open(f[0],'rt')as s:
   for l in s:
    if l.startswith('!series_matrix_table_begin'):break
   x=pd.read_table(s,comment='!',index_col=0)
  x.index=x.index.astype(str)
  assert not x.index.duplicated().any()
  return x.groupby(mp).median().T
 else:
  with gzip.open(f[0],'rt')as s:
   desc=[]
   for l in s:
    if l.startswith('!series_matrix_table_begin'):break
    if l.startswith('!Sample_geo_accession'):idx=next(csv.reader([l],delimiter='\t'))[1:]
    if l.startswith('!Sample_description'):desc.append(next(csv.reader([l],delimiter='\t'))[1:])
  x=pd.read_csv(f[1],index_col=0)
  desc=[None,m[m.project.eq('GEO/GSE139179')].set_index('sample_id').loc[idx].title.str.split(';').str[0].tolist()]
  assert len(set(desc[1]))==len(idx) and set(desc[1])==set(x.columns) and x.min().min()<0
  x=x[desc[1]].set_axis(idx,axis=1)
  ref=pd.read_table(R/'HiMOHub_step8/core/ensembl.tsv').drop_duplicates('id',keep=False).set_index('id').gene
  lab=ref.reindex(x.index.str.split('.').str[0]).values
  return x.groupby(lab).median().T
def data():
 am=pd.read_table(R/'HiMOHub_phase3_final/bulk/array_map.tsv.gz',dtype=str)
 mp=am[(am.platform=='GPL13158')&am.symbol.isin(allg)].set_index('feature').symbol
 assert mp.index.is_unique
 meta={};gene={}
 for code in studies:
  x=read(code,mp);x=x.loc[:,x.columns.intersection(allg)]
  if code=='100833':
   d=pd.read_pickle(V/'holdout/data/cd.pkl')[-1]
   d=d[d.active.notna()].copy()
   k=['who','site','week']
   a=d[k+['active']].join(x)
   a=a[a.groupby(k).active.transform('nunique').eq(1)].groupby(k).mean().reset_index()
   z0=pd.read_pickle(W/'core22/private/measurements.pkl')[0]
   pd.testing.assert_frame_equal(z0[k+['active']],a[k+['active']])
   t=z0[k+['active','sequence']].rename(columns={'active':'score'})
   t['ind']=t.sequence.str.startswith('Ust').astype(float)
   t['maint']=t.sequence.str.endswith('Ust').astype(float)
   x=a[x.columns]
  elif code=='112366':
   a=pd.read_pickle(W/'core22/private/external.pkl')[1][code]
   t=a[['who','site','visit','severity']].rename(columns={'severity':'score','visit':'week'})
   t['ind']=a.arm.eq('Active').astype(float)
   t['maint']=a.maint.str.startswith('Ust').astype(float)
   x=x.loc[t.index]
  else:
   g=m[m.project.eq('GEO/GSE'+code)].set_index('sample_id')
   sx=pd.DataFrame([{v.split(': ',1)[0]:v.split(': ',1)[1]for v in json.loads(s)if ': 'in v} for s in g.characteristics_json],index=g.index)
   t=pd.DataFrame({'who':sx['patient id'],'site':sx['exact location'],'week':sx.time.map({'T0':0,'T26':26,'T52':52,'T106':106}),'score':pd.to_numeric(sx['sescd local'],errors='coerce')})
   t=t.dropna(subset=['week']);t=t[t.site!='NA'];t=t[~t.duplicated(['who','site','week'],keep=False)]
   x=x.loc[t.index]
  assert not t.duplicated(['who','site','week']).any()
  print(code,x.shape,'missing',allg-set(x), 'low var',x.columns[x[t.week==0].std()<.05].to_list(),flush=True)
  print(t.groupby('week').score.describe(),flush=True)
  assert x.notna().all().all() and t.index.equals(x.index)
  gene[code]=x
  meta[code]=t
 pd.to_pickle([meta,gene],Q/'sources.pkl')
if __name__=='__main__':data()
