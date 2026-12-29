from pathlib import Path
import pandas as pd,numpy as np, gzip,csv,json,re,hashlib
D=Path(__file__).resolve().parent;W=D.parent;R=W.parent;V=R/'cellular_landscape';P=D/'private';O=D/'public'
files={'GSE193677_MSCCR_Biopsy_counts.txt.gz': '94c85e2f97b5151292cf52f0792011521f11c456b9d4d9d3cdb9722683a8ced3','GSE193677_series_matrix.txt.gz':'7b155e6b1c7d1c39343c06f39b1ca4cff8af2d6ea7e92ed2e057f42c49bac362'}
def save(x,k):
 if not isinstance(x,pd.DataFrame): x=pd.DataFrame(x)
 x.to_csv(O/f'Clinical28_{k}.tsv',sep='\t',index=False,float_format='%.11g');return x
def metadata():
 with gzip.open(P/'GSE193677_series_matrix.txt.gz','rt') as f:
  d={}
  for line in f:
   fields=next(csv.reader([line],delimiter='\t'))
   if not fields:continue
   if fields[0]=='!Sample_characteristics_ch1':
    k=fields[1].split(': ')[0];assert k not in d
    assert all(s.startswith(k+': ') for s in fields[1:]);d[k]=[s[len(k)+2:] for s in fields[1:]]
   elif fields[0] in ['!Sample_title','!Sample_geo_accession']:
    d[fields[0][8:]]=fields[1:]
 m=pd.DataFrame(d).replace('NA',np.nan)
 m.index=m.title.str.split(',').str[0];m.index.name='sample'
 m['pid']=m.index.str.extract(r'^MSCCR_reGRID_([0-9]+)_Biopsy_[0-9]+$',expand=False)
 assert m.pid.notna().all() and m.index.is_unique and m.geo_accession.is_unique
 m=m.rename(columns={'ibd_disease':'dx','regionre':'site','nancyindex':'nancy','ibdmesuc_mayo_score':'Mayo'})
 m['ileal']=m.site.eq('Ileum').astype(int)
 for k in ['nancy','max_nancy','ghas_sum7','endoremiss','Mayo']: m[k]=pd.to_numeric(m[k],errors='raise')
 for k in ['dx','demographics_gender','study_eligibility_age_at_endo','Mayo','endoremiss','max_nancy']:
  assert m.groupby('pid')[k].nunique().max()<=1
 return m
if __name__=='__main__':
 m=metadata()
 print('MSCCR',m.shape,m.pid.nunique())
 print(m.groupby(['dx','site']).agg({'pid':'nunique','nancy':'count','ghas_sum7':'count'}))
 print(m.dropna(subset=['nancy']).groupby(['dx','endoremiss']).agg({'pid':'nunique','nancy':'count','ghas_sum7':'count'}))
 print(m.groupby(['dx','endoremiss']).Mayo.value_counts())
 print(m.groupby(['pid','site']).size().value_counts())
 print(m[m.dx.eq('UC')].groupby('pid').nancy.max().value_counts(dropna=False))
