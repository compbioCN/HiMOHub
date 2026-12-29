from pathlib import Path
import numpy as np,pandas as pd
from scipy import stats
O=Path(__file__).resolve().parent
R=O.parents[1]
def read(f,**kw):return pd.read_csv(R/f,sep='\t',low_memory=False,**kw)
def save(d,n):
 d.to_csv(O/(n+'.tsv'),sep='\t',index=False,float_format='%.10g')
def BH(p):return stats.false_discovery_control(np.asarray(p))
a,b=[np.load(R/f,mmap_mode='r') for f in ['reference_atlas/release/analysis_rows.npy','program_discovery/discovery/population/archive_row.npy']]
assert len(a)==23031807 and np.array_equal(a,b)
f=read('program_families/atlas/families.tsv')
cat=read('cellular_landscape/landscape/catalog.tsv').set_index('signature').loc[f.family]
assert len(f)==85 and np.array_equal(f.genes,cat.genes)
gs=cat.genes.str.split('|').apply(set).to_dict()
maps={
 'early_RA_vs_controls':('ALTRA','RA','RA'),
 'GSE317366_CD_vs_nonIBD':('GSE317366','CD','IBD'),
 'GSE317366_UC_vs_nonIBD':('GSE317366','UC','IBD'),
 'GSE197546_active_sJIA_noMAS_vs_controls':('GSE197546','Active sJIA','Still'),
 'ImmunAID_BD_MS':('ImmunAID','Behcet','Behcet'),
 'ImmunAID_Still_MS':('ImmunAID','Still','Still'),
 'PXD080484_2477_Sepsis_1':('PXD080484','Sepsis 2477','Sepsis'),
 'PXD080484_2739_Sepsis_1':('PXD080484','Sepsis 2739','Sepsis'),
 'PXD080484_2739_Pancr_1':('PXD080484','Pancreatitis','Pancreatitis'),
 'IBDome_CD_nonIBD':('IBDome','CD','IBD'),
 'IBDome_UC_nonIBD':('IBDome','UC','IBD'),
 'PXD007535_Aggressive_vs_healthy':('PXD007535','Aggressive PD','Periodontitis'),
 'PXD007535_Chronic_vs_healthy':('PXD007535','Chronic PD','Periodontitis'),
 'PXD007535_Gingivitis_vs_healthy':('PXD007535','Gingivitis','Gingivitis')}
def prepare():
 x=[]
 for version in ['study_atlas', 'shared_controls', 'study_harmonization']:
  for v in pd.read_csv(R/version/'multi/evidence.tsv.gz',sep='\t',chunksize=50000,dtype=str):
   d=v[v.contrast.isin(maps)]
   if len(d): x.append(d)
 p=read('assay_comparisons/protein/evidence.tsv.gz')
 p=p[p.contrast.isin(maps)].copy()
 p['project']='IBDome'
 p['unit']='subject'
 aliases=read('bulk_contrasts/genetic/protein_map.tsv').set_index('uniprot').gene.to_dict()
 aliases.update(dict(P13725='OSM',O43557='TNFSF14',P14210='HGF',P22301='IL10',P01375='TNF',P06127='CD5',P80511='S100A12',O95630='STAMBP',P12034='FGF5'))
 p['gene']=p.feature.str.split('|').str[1].map(aliases)
 assert p.gene.notna().all()
 p['tissue']='serum'
 p['scale']='NPX'
 p['modality']='Olink'
 d=pd.concat(x+[p],ignore_index=True)
 d[['study','condition','family']]=pd.DataFrame(d.contrast.map(maps).to_list())
 d=d[['study','condition','family','contrast','feature','gene','unit','tissue','modality','scale','n1','n0','effect','se','lo','hi','p','fdr']]
 for k in ['n1','n0','effect','se','lo','hi','p','fdr']: d[k]=pd.to_numeric(d[k])
 assert set(d.contrast)==set(maps)
 save(d,'protein_input')
 return d
def extract(d):
 d=d[d.gene.notna()].copy()
 d=d[d.gene.str.match(r'^[A-Za-z0-9.-]+$')].copy()
 # Directional conjunction over sources and disease families. Remove one source or disease
 # at a time, Bonferroni-test for any signal among remaining hypotheses, retain worst P.
 # Includes every assay and shared-control comparison in multiplicity correction.
 records=[]
 for g,y in d.groupby('gene'):
  ns=y.study.nunique()
  nf=y.family.nunique()
  if min(ns,nf)<2:continue
  p=np.where(y.effect>0, y.p/2, 1-y.p/2)
  p=np.vstack([p,np.where(y.effect<0,y.p/2,1-y.p/2)])
  pr=np.zeros(2)
  for col in [y.study.to_numpy(),y.family.to_numpy()]:
   for code in set(col):
    k=col!=code
    pr=np.maximum(pr,(p[:,k].min(axis=1)*k.sum()).clip(max=1))
  records.append((g,len(y),ns,nf,pr[0],pr[1],min(1,2*min(pr)),1 if pr[0]<pr[1] else -1 if pr[0]>pr[1] else 0))
 r=pd.DataFrame(records,columns=['gene','tests','sources','families','up_p','down_p','p','sign'])
 if len(r):r['q']=BH(r.p)
 return r.sort_values('p')
def main():
 d=prepare()
 b=d.query('tissue!="saliva"')
 z=extract(b)
 z['programs']=z.gene.apply(lambda g:' | '.join(cat.loc[s,'name'] for s,k in gs.items() if g in k))
 save(z,'recurrent_blood')
 print('All features',len(b),'sources',b.study.nunique(),'family',b.family.nunique(),'tested',len(z),'BH',sum(z.q<.05))
 print(z.head(13).to_string(index=False))
 print(b.groupby(['study','condition']).gene.nunique())
 for k in ['PF004','PF011']:
  print(k,z[z.gene.isin(gs[k])][['gene','p','q']].sort_values('p').head())
 for subset,n in [(b.query("unit=='subject'"),'subjects'),(b.query("modality=='SomaScan'"),'aptamers')]:
  r=extract(subset);save(r,n);print(n,len(r),sum(r.q<.05),r.head(4))
if __name__=='__main__':main()
