from pathlib import Path
import gzip,csv,sys,collections
import pandas as pd, numpy as np
D=Path(__file__).resolve().parent;P=D/'private';O=D/'public';B=D.parents[1]
src=pd.read_table(B/'source_registry/tables/file_index.tsv')
def files(k):return [Path(f) for f in src[src.projects=='GEO/GSE'+k].original_path.tolist()]
def head(f):
 d=collections.defaultdict(list)
 with gzip.open(f,'rt',errors='replace')as z:
  for l in z:
   if l.startswith('!series_matrix_table_begin'):break
   if not l.startswith(('!Series','!Sample')):continue
   a=next(csv.reader([l],delimiter='\t'));d[a[0].split('_',1)[-1]].append(a[1:])
 return d
if __name__=='__main__':
 for k in sys.argv[1:]:
  f=files(k)or list(P.glob('GSE'+k+'*gz'))
  if not f:print(k,'missing');continue
  print(k,[q.name for q in f][:5])
  if not 'matrix' in f[0].name:continue
  d=head(f[0]);print(d['overall_design'][0][0][:220],set(d['platform_id'][0]))
  v=d['title'][-1]; print(v[:2],v[-1])
  print(','.join([q[0] for q in d['characteristics_ch1']])[:280]);print(';'.join(s[0] for s in d['description'])[:100])
