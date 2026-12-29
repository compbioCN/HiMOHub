"""Extract deposited human spatial spots, keeping the study metadata and source of positions."""
from inventory import *
from scipy.sparse import csr_matrix
from scipy.io import mmread
from threadpoolctl import threadpool_limits
import numpy as np, h5py,hashlib,collections
M=D/'intermediate';M.mkdir(exist_ok=True)
E=R/'HiMOHub_step14/ecology'
F=pd.read_table(E/'signatures.tsv')
meta=pd.read_table(E/'cell_meta.tsv').query('q<.05')
pairs=sorted(set(tuple(sorted(i))for i in zip(meta.A,meta.B)))
G={k:list(f.gene)for k,f in F.groupby('key')if k in set(meta.A)|set(meta.B)|{'PF004','PF014'}}
proxy=['LST1 CSF1R TYROBP AIF1 FCER1G','KRT8 KRT18 KRT19 EPCAM KRT14 KRT5','DCN COL1A1 COL1A2 PDGFRA','VWF PECAM1 CDH5 CLDN5','TRAC CD3D CD3E CD2','CD79A MS4A1 CD19 BANK1']
genes=sorted(set(sum(G.values(),[])+(' '.join(proxy)).split()))
def save(src,study,group,dx,donor,sec,row,col,X,g):
 f=M/f'{sec}.npz'
 if f.exists():return
 v=X.sum(1).A1;nt=(X>0).sum(1).A1
 sel=(v>=100)&(nt>=50)
 row,col=np.array(row)[sel],np.array(col)[sel]
 if len(row)<20:return
 assert len(np.unique(np.c_[row,col],axis=0))==len(row)
 counts=collections.Counter(g)
 idx={k:i for i,k in enumerate(g)if k in genes and counts[k]==1}
 obs=np.array([key in idx for key in genes])
 A=np.full((len(row),len(genes)),np.nan)
 A[:,obs]=X[sel][:,[idx[k] for k in genes if k in idx]].toarray()
 assert np.nanmin(A)>=0
 donor=hashlib.sha256((study+'|'+str(donor)).encode()).hexdigest()[:16]
 np.savez_compressed(f,src=src,study=study,group=group,dx=dx,donor=donor,sec=sec,row=row,col=col,umi=v[sel],det=nt[sel],counts=A.astype(np.float32),genes=np.array(genes))
 print(study,dx,group,sec,len(row),obs.sum(),flush=True)
def position(path):
 a=pd.read_csv(path,header=None,low_memory=False)
 if a.iloc[0,0]=='barcode':a=a.iloc[1:]
 a=a.set_index(0).astype(float)
 assert a.index.is_unique
 return a
def get(k):
 a={}
 for l in metadata(k):
  if 'Sample'not in l[0]:continue
  if l[0].startswith('!Sample_character'):
   a[l[1].split(':')[0]]=[z.partition(':')[2].strip() for z in l[1:]]
  else:a[l[0][8:]]=l[1:]
 return pd.DataFrame(a)
def ten(k):
 manifest=d[d.projects.eq('GEO/GSE'+k)]
 if k=='202011':
  # All 4,992 spot barcodes of the same standard Visium array must map identically in both independently supplied position files.
  ref=[]
  for j in ['318039','277435']:
   a=d[d.projects.eq('GEO/GSE'+j)&d.name.str.contains('positions')]
   ref.append(position(a.iloc[0].path).sort_index()[[2,3]])
  assert ref[0].equals(ref[1]) and len(ref[0])==4992
 for _,z in get(k).iterrows():
  gsm=z.geo_accession
  if (M/f'{gsm}.npz').exists():continue
  sel=manifest[manifest.name.str.startswith(gsm+'_')]
  def path(n):
   ss=sel[sel.name.str.endswith(n)]
   assert len(ss)==1
   return ss.path.iloc[0]
  if k=='202011':
   if gsm in ['GSM6086636','GSM6086637']:continue # Unpaired lesions
   group={'Lesional':'lesion','Non-Lesional':'reference','Healthy':'healthy'}[z['disease status']]
   dx=z.title.split()[0];donor=dx+z.individual;src='Skin II'
   pos=ref[0]
  else:pos=position(path('positions_list.csv.gz'))
  if k=='318039':
   dx=z.phenotype;group='healthy' if dx.startswith('healthy')else'disease';donor=z.title;src='Lung'
  if k=='347797':
   dx=z['publication annotation'][:2];group='healthy' if dx=='NH'else('osteoarthritis'if dx=='OA'else'disease');donor=z['publication annotation'];src='Synovium'
  if k=='277435':
   dx=z['tissue pathology'];group='disease';donor=z['case id'];src='Brain'
  if k in ['318039','202011']:
   with h5py.File(path('_matrix.h5'))as f:
    o=f['matrix'];g=o['features/name'].asstr()[:]
    bc=o['barcodes'].asstr()[:]
    X=csr_matrix((o['data'][:],o['indices'][:],o['indptr'][:]),shape=tuple(o['shape'][:][::-1]))
  else:
   g=pd.read_table(path('features.tsv.gz'),header=None,keep_default_na=False)[1].values
   bc=pd.read_table(path('barcodes.tsv.gz'),header=None)[0].values
   with threadpool_limits(limits=1):X=mmread(path('matrix.mtx.gz')).T.tocsr()
  assert X.shape==(len(bc),len(g))
  p=pos.loc[bc];sel=(p[1]==1).values if 1 in p else np.ones(len(p),bool)
  save(src,'GSE'+k,group,dx,donor,gsm,p[2][sel],p[3][sel],X[sel],g)
def gland():
 gn=pd.read_table(R/'HiMOHub_phase3_final/multi/gland_donors.tsv').query('status=="case"').merge(d[['file_id','path']],on='file_id')
 pos=pd.read_table(R/'HiMOHub_phase3_final/multi/gland_positions.tsv.gz',usecols=['donor','row','col','umi'])
 for f,t in gn.groupby('path'):
  with h5py.File(f)as h:
   x=h['X'];o=h['obs']
   def read(k,g=o):
    e=g[k]
    if isinstance(e,h5py.Group):return e['categories'].asstr()[:][e['codes'][:]]
    return e[:]
   dm=np.array([hashlib.sha256(('gland|'+v).encode()).hexdigest()[:16] for v in read('donor_id')])
   X=csr_matrix((x['data'][:],x['indices'][:],x['indptr'][:]),shape=x.attrs['shape'])
   nm=list(read('feature_name',h['var']))
   for donor in t.donor:
    m=dm==donor
    order=pd.DataFrame(dict(row=read('array_row')[m],col=read('array_col')[m],idx=np.flatnonzero(m)))
    z=pos[pos.donor==donor].merge(order,on=['row','col'],validate='one_to_one')
    assert len(z)==(pos.donor==donor).sum() and np.allclose(z.umi,X[z.idx].sum(axis=1).A1)
    save('Gland','CELLxGENE','disease','SjD',donor,'G'+str(gn.index[gn.donor==donor][0]),z.row,z.col,X[z.idx],nm)
def skin():
 mor=pd.read_table(R/'HiMOHub_phase3/multi/spatial_moran.tsv').drop_duplicates('section')
 with h5py.File(d[d.name=='GSE206391_Preprocessed_data.h5'].path.iloc[0])as h:
  def read(k):
   o=h['obs'][k][:]
   if k not in h['obs/__categories']:return o
   cats=h['obs/__categories'][k][:]
   return np.array([v.decode()if isinstance(v,bytes)else str(v)for v in cats])[o]
  area=read('in_tissue')==1
  secs=read('sample')
  names=h['var/gene_name'].asstr()[:]
  row,col=read('array_row'),read('array_col')
  patient=read('patient').astype(str)
  bio=read('biopsy_type')
  diagnoses=get('206391').groupby('patient').disease.unique().map(lambda v:v[0]if len(v)==1 else '')
  for sec in np.unique(secs):
   if sec.startswith('P21093'):continue # Mixed capture areas
   ix=np.flatnonzero((secs==sec)&area)
   if not len(ix): continue
   assert len(np.unique(patient[ix]))==1 and len(np.unique(bio[ix]))==1
   donor=patient[ix[0]]
   group={'LESIONAL':'lesion','NON LESIONAL':'reference'}[bio[ix[0]]]
   dx={'lichen planus':'LP','atopic dermatitis':'AD','psoriasis':'PSO'}[diagnoses.loc[donor]]
   if donor=='15':continue # lesion only
   if sec in mor.section.values:
    prior=mor.set_index('section').loc[sec]
    assert int(donor)==prior.subject and group==prior.tissue_status and dx==('AD' if float(prior.disease_id)==6.02 else 'PSO')
   if (M/f'{sec}.npz').exists():continue
   assert np.all(np.diff(ix)==1)
   X=csr_matrix(h['layers/counts'][int(ix[0]):int(ix[-1])+1,:])
   save('Skin I','GSE206391',group,dx,donor,sec,row[ix],col[ix],X,names)
if __name__=='__main__':
 for k in sys.argv[1:]:
  if k=='skin':skin()
  elif k=='gland':gland()
  else:ten(k)
