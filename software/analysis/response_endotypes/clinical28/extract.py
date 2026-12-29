from read import *
blood='GSE186507_MSCCR_Blood_counts.txt.gz'
files[blood]='737c891dfd36acb085ca3c80a4fd05b8829d13808dab4688da8f864d0bdd29ec'
blood0='GSE186507_series_matrix.txt.gz'
paths=pd.read_table(R/'source_registry/tables/file_index.tsv')
paths=paths[paths.name.isin([blood,blood0])].set_index('name').original_path.map(Path).to_dict()
def genes():
 b=pd.read_table(V/'landscape/catalog.tsv').set_index('short')
 g={'S100':['S100A8','S100A9'],'Phagocytes':'TYROBP FCER1G CSF1R AIF1 LST1'.split(),'Lymphocytes':'TRAC CD3D CD3E CD2'.split(),'Stroma':'DCN LUM COL1A1 COL3A1'.split(),'Epithelium':'KRT8 KRT18 KRT19 EPCAM'.split()}
 for k in ['S100 response','Epithelial stress']:
  g[k]=[i for i in b.loc[k,'genes'].split('|') if i not in g['S100']]
 assert len(sum(g.values(),[]))==len(set(sum(g.values(),[])))==75
 return g
def counts(file,keep):
 # Parse original fractional counts in streamed rows. Retain all genes for library size.
 with gzip.open(file,'rt') as f:
  head=next(csv.reader([next(f)],delimiter=' '))
  assert len(head)==len(set(head))
  lib=np.zeros(len(head));d={}; seen=set()
  for line in f:
   name,data=line.split(' ',1)
   v=np.fromstring(data,sep=' ')
   assert len(v)==len(head) and v.min()>=0
   k=name.strip('"')
   assert k not in seen
   seen.add(k)
   lib+=v
   if k in keep:d[keep[k]]=v
 assert lib.min()>0
 print(file.name,'original:',len(seen),len(head),'mapped:',len(d),flush=True)
 return np.log2(pd.DataFrame(d,index=head).div(lib,axis=0)*1e6+1)
def run():
 for name,h in files.items():
  assert hashlib.sha256(paths.get(name,P/name).read_bytes()).hexdigest()==h
 g=genes(); target=sum(g.values(),[])
 en=pd.read_table(R/'reference_atlas/core/ensembl.tsv').drop_duplicates('gene',keep=False).set_index('gene').id
 keep={en[x]:x for x in target if x in en}
 assert len(keep)==len(target)
 t,x=pd.read_pickle(V/'phenotype/private/IBD.pkl')
 t=t[t.resected.eq(0)].copy();x=x.loc[t.index,target]
 assert x.notna().all().all() and x.index.equals(t.index)
 m=metadata(); y=counts(P/next(iter(files)),keep)
 assert set(y.index)==set(m.index) and m.index.is_unique
 m=m[m.dx.isin(['CD','UC'])].copy();y=y.loc[m.index]
 u=counts(paths[blood],{en[k]:k for k in g['S100']})
 u.index=u.index.str.extract(r'^MSCCR_reGRID_([0-9]+)$',expand=False)
 b=pd.read_pickle(V/'follow/private/meta.pkl').query("project=='GEO/GSE186507'").copy()
 b.index=b.title.str.extract(r'^MSCCR_reGRID_([0-9]+),',expand=False)
 assert b.index.is_unique and set(u.index)==set(b.index)
 meta=pd.DataFrame([dict(i.split(': ',1)for i in json.loads(ss))for ss in b.characteristics_json],index=b.index).replace('NA',np.nan)
 mm=m.groupby('pid').first()
 ids=mm.index.intersection(meta.index)
 for k,j in [('dx','ibd_disease'),('demographics_gender','demographics_gender'),('study_eligibility_age_at_endo','study_eligibility_age_at_endo'),('crp_jjmgl_log2','crp_jjmgl_log2'),('log2_fecalcalpro_mgperg','log2_fecalcalpro_mgperg')]:
  print(k,len(ids),(mm.loc[ids,k].fillna('-')!=meta.loc[ids,j].fillna('-')).sum(),flush=True)
  assert (mm.loc[ids,k].fillna('-')==meta.loc[ids,j].fillna('-')).all()
 u=u.loc[ids]
 print(t.pid.nunique(),x.shape, m.pid.nunique(),y.shape,u.shape)
 print('missing',set(x)-set(y),'invariant',list(x.columns[x.std().eq(0)]),list(y.columns[y.std().eq(0)]))
 pd.to_pickle((t,x,m,y,u),P/'inputs.pkl')
if __name__=='__main__':run()
