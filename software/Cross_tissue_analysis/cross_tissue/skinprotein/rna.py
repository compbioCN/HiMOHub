from pathlib import Path
import gzip,csv,pandas as pd
D=Path(__file__).resolve().parent
R=D.parents[1]
studies=[]
for project in ['study_harmonization','assay_comparisons']:
 path=R/project/'bulk'
 d=pd.read_table(path/'contrasts.tsv',dtype={'disease_id':str})
 q=d.loc[(((d.disease_id=='06.01')&(d.tissue=='skin')&d.group0.isin(['normal','healthy','skin control','control']))|((d.disease_id=='02.02')&d.tissue.str.contains('colon|intest')&d.group0.isin(['control','normal','healthy'])))&(d.role=='tissue_check')].copy()
 print(q[['contrast','block_id','unit']].to_string(index=False),flush=True)
 q['organ']=q.disease_id.map({'06.01':'Skin','02.02':'Gut'})
 keys=set(q.contrast)
 with gzip.open(path/'evidence.tsv.gz','rt')as f:
  hdr=f.readline()
  with open(D/(project+'.tsv'),'w')as o:
   o.write(hdr)
   for l in f:
    if l.split('\t',1)[0] in keys:o.write(l)
 studies.append(q)
pd.concat(studies).to_csv(D/'rna_sources.tsv',index=False,sep='\t')
