from pathlib import Path
import pandas as pd,gzip,sys,csv
D=Path(__file__).resolve().parent
R=D.parents[1]
d=pd.read_table(R/'source_registry/tables/manifest.tsv')
def metadata(k):
 u=d[d.projects.eq('GEO/GSE'+k)]
 with gzip.open(u[u.name.str.contains('series_matrix')].path.iloc[0],'rt',errors='replace') as f:
  for l in csv.reader(f,delimiter='\t'):
   if not l:continue
   if l[0]=='!series_matrix_table_begin':break
   if l[0] in ['!Series_title','!Series_overall_design','!Sample_geo_accession','!Sample_title','!Sample_characteristics_ch1','!Sample_source_name_ch1','!Sample_organism_ch1']:yield l
if __name__=='__main__':
 for k in sys.argv[1:]:
  u=d[d.projects.eq('GEO/GSE'+k)]
  print(k,*list(u.name[1:6]))
  for l in metadata(k):print(l[0][8:],(' '.join(l[1:]))[:165])
