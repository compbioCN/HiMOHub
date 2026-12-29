"""Recreate the matched RNA matrices from fixed HiMOHub inputs. No subject data are exported."""
from pathlib import Path
import pandas as pd, numpy as np, csv, gzip, hashlib
H=Path(__file__).resolve().parent
R=H.parent.parent
out=H/'public'
tmp=H/'private'
cohort=R/'response_endotypes/clinical28/private'
atlas=R/'response_endotypes/modules28/public/Module28_atlas.tsv'
markers=pd.read_table(atlas).set_index('program')
genes={k:v.split('|') for k,v in markers.genes.items()}
assert len(genes)==85 and (markers.coordination=='Replicated').sum()==15
target=set(sum(genes.values(),[]))
def raw(f,mapping):
 with gzip.open(f,'rt') as inp:
  head=next(csv.reader([next(inp)],delimiter=' '))
  total=np.zeros(len(head))
  hit={}
  seen=set()
  for line in inp:
   key,rest=line.split(' ',1)
   k=key.strip('"')
   assert k not in seen
   seen.add(k)
   a=np.fromstring(rest,sep=' ')
   assert len(a)==len(head) and np.all(a>=0)
   total+=a
   if k in mapping:hit[mapping[k]]=a
  assert len(head)==len(set(head)) and total.min()>0
 print(f.name,len(seen),len(head),len(hit),flush=True)
 return np.log2(1+pd.DataFrame(hit,index=head).div(total,axis=0)*1e6)
def prepare():
 out.mkdir(exist_ok=True);tmp.mkdir(exist_ok=True,mode=0o700)
 p=R/'cellular_landscape/phenotype/private/IBD.pkl'
 em=R/'reference_atlas/core/ensembl.tsv'
 patients=cohort/'inputs.pkl'
 t,_,m,old,b0=pd.read_pickle(patients)
 t=t.copy()
 t['site']=t.tissue.replace({'ileum neoterminal':'ileum'})
 x=pd.read_pickle(p)[1].loc[t.index]
 en=pd.read_table(em).drop_duplicates('gene',keep=False).set_index('gene').id
 keep={en[k]:k for k in sorted(target) if k in en}
 f1=cohort/'GSE193677_MSCCR_Biopsy_counts.txt.gz'
 f2=cohort/'GSE186507_MSCCR_Blood_counts.txt.gz'
 y=raw(f1,keep).loc[m.index]
 blood=raw(f2,keep)
 blood.index=blood.index.str.extract(r'^MSCCR_reGRID_([0-9]+)$',expand=False)
 assert blood.index.is_unique and not blood.index.hasnans and b0.index.is_unique
 b=blood.loc[b0.index]
 np.testing.assert_allclose(y[b0.columns],old[b0.columns])
 np.testing.assert_allclose(b[b0.columns],b0)
 assert all(z.index.is_unique and z.columns.is_unique for z in (t,x,m,y,b))
 pd.to_pickle((t,x,m,y,b),tmp/'bulk.pkl')
 cd=R/'tissue_niches/holdout/data/cd.pkl';d=pd.read_pickle(cd)[-1]
 a=R/'study_harmonization/bulk/array_map.tsv.gz'
 am=pd.read_table(a,dtype=str)
 mp=am[(am.platform=='GPL13158')&am.symbol.isin(target)].set_index('feature').symbol
 assert mp.index.is_unique
 mat=Path(pd.read_table(R/'source_registry/tables/file_index.tsv',usecols=['name','original_path']).query('name=="GSE100833_series_matrix.txt.gz"').original_path.item())
 with gzip.open(mat,'rt') as stream:
  for l in stream:
   if l.startswith('!series_matrix_table_begin'):break
  arr=pd.read_table(stream,index_col=0,comment='!')
 arr.index=arr.index.astype(str)
 arr=arr.groupby(mp).median().T.loc[d.index]
 print(arr.shape, arr.stack().quantile([.05,.95]),flush=True)
 assert arr.index.is_unique and d.index.is_unique
 pd.to_pickle((d,arr),tmp/'cd.pkl')
 info=[]
 for f in [atlas,patients,p,em,f1,f2,cd,a,mat]:
  h=hashlib.sha256()
  with f.open('rb') as stream:
   for piece in iter(lambda:stream.read(2**20),b''):h.update(piece)
  info.append([str(f.relative_to(R)) if f.is_relative_to(R) else f.name,f.stat().st_size,h.hexdigest()])
 pd.DataFrame(info,columns=['file','bytes','sha256']).to_csv(out/'sources.tsv',sep='\t',index=False)
if __name__=='__main__':prepare()
