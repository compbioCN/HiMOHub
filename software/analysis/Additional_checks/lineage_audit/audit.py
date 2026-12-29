"""Post hoc study of Extended Data Fig. 4. Recompute lineage allocation with uniform T and monocyte/macrophage comparison. Keep source and sampling site fixed. Never pool cells as replicates."""
from pathlib import Path
import numpy as np,pandas as pd
from scipy import stats as st
O=Path(__file__).resolve().parent
R=O.parents[2]; V=R/'clinical_and_agent_studies/biology29/public'; D=R/'response_endotypes/modules28/private'
# Exact row selection already applied by modules28/prepare.py. Check the population used for pseudobulk.
sel=np.load(R/'reference_atlas/release/analysis_rows.npy',mmap_mode='r')
assert len(sel)==23031807 and np.array_equal(sel,np.load(R/'program_discovery/discovery/population/archive_row.npy',mmap_mode='r'))
s=pd.read_table(V/'Inflammation29_shares.tsv').query("analysis=='Full'")
assert s.block.nunique()==s.source.nunique()==len(s)==43
g=pd.read_table(V/'Inflammation29_genes.tsv')
assert g.gene.nunique()==57
x,Z,genes=pd.read_pickle(D/'data.pkl')
p=pd.read_pickle(D/'pairs.pkl')
assert (x.n>=10).all() and (x.mapped>=5000).all() and x.modality.eq('cell').all() and x.scale.eq('counts').all()
out=[]
for i in s.itertuples():
 q=p[p.block.eq(i.block)&p.project.eq(i.project)&p.tissue.eq(i.tissue)&p[i.partner].gt(0)].copy()
 assert len(q)==i.n and q.donor.nunique()==i.n
 ix=np.stack([x[x.lineage.eq(k)].reset_index().set_index('uid').loc[q.uid,'index'].values for k in ['T','MonoMac',i.partner]],1)
 assert x.n.values[ix].sum()==i.profiles
 q['partner']=i.partner
 for panel,gg in g.groupby('program'):
  a=Z[ix][:,:,[genes.index(z) for z in gg.gene]]
  assert np.isfinite(a).sum(2).min()>=.8*len(gg)
  score=np.nanmean(a,axis=2)
  for suffix,num in [('triplet',3),('pair',2)]:
   den=score[:,:num].sum(1)
   q[panel+'_'+suffix]=score[:,1]/np.where(den>0,den,np.nan)
 q=q.dropna(subset=['IFN_triplet','S100_triplet'])
 q['triplet']=100*(q.S100_triplet-q.IFN_triplet)
 q['pair']=100*(q.S100_pair-q.IFN_pair)
 assert len(q)==i.people
 np.testing.assert_allclose(q.triplet.mean()/100,i.MonoMac_difference,atol=1e-9)
 out.append(q)
a=pd.concat(out)
assert len(a)==1304 and not a.duplicated(['block','donor']).any()
regions={'Blood':['PBMC','blood','white blood cells'],'Gut':['duodenum','ileum','intestine','colon','mucosa of sigmoid colon','ileal mucosa','rectum'],'Respiratory':['bronchus','lung','lung parenchyma'],'Synovium or synovial fluid':['synovial fluid','synovial membrane'],'Skin':['skin'],'Endometrium':['endometrium'],'Cerebrospinal fluid':['CSF'],'Gingiva':['gingiva'],'Labial gland':['labial gland'],'Carotid artery':['carotid artery segment']}
a['region']=a.tissue.map({j:k for k,v in regions.items() for j in v})
assert a.region.notna().all()
dnames={'01.01':'Rheumatoid arthritis','01.02':'Systemic lupus erythematosus','01.04':'Sjögren disease','01.05':'Systemic sclerosis','01.07':'Juvenile dermatomyositis','02.01':'Crohn disease','02.02':'Ulcerative colitis','02.06':'MAFLD or MASH','03.02':'COPD','04.02':'Neuromyelitis optica spectrum disorder','05.01':'Atherosclerosis','06.01':'Psoriasis','06.02':'Atopic dermatitis','08.01':'Periodontitis','09.01':'Sepsis'}
a['dx']=a.diagnosis_code.map(dnames)
assert a.loc[a.diagnosis_code!='','dx'].notna().all()
def summary(vals,label,name,n):
 h=vals.dropna().values
 out=dict(stratum=label,contrast=name,source_count=len(h),donor_codes=n,higher=int((h>0).sum()),mean_pp=h.mean(),minimum_pp=h.min(),maximum_pp=h.max())
 if len(h)>=3:
  t=st.ttest_1samp(h,0)
  out.update(L=t.confidence_interval().low,H=t.confidence_interval().high,P=t.pvalue)
 return out
def save(z,key):
 z.to_csv(O/(key+'.tsv'),sep='\t',index=False,float_format='%.11g')
def group(keys,mask,minimum=8):
 t=a[mask].groupby(['block','source','fold','region','partner','project','tissue']+keys).agg(n=('triplet','size'),n_pair=('pair','count'),triplet=('triplet','mean'),pair=('pair','mean'),S100=('S100_triplet','mean'),IFN=('IFN_triplet','mean')).reset_index()
 t.loc[t.n_pair<minimum,'pair']=np.nan
 return t[t.n>=minimum]
def main():
 print(a.groupby(['reference_class','diagnosis_code']).size().to_string())
 print('pair missing',a.pair.isna().sum())
 src=group([],a.source.notna())
 save(src,'source')
 srcdx=group(['dx','diagnosis_code'],a.reference_class.eq('case')&a.dx.notna())
 save(srcdx,'case_diagnosis')
 rc=group(['reference_class'],a.reference_class.isin(['case','control']))
 save(rc,'case_control')
 print(srcdx[['source','dx','n','triplet','pair']].to_string(index=False))
 q=[]
 for key,frame in [('All',src),*src.groupby('fold'),*src.groupby('region'),*src.groupby('partner'),*srcdx.groupby('dx'),*rc.groupby('reference_class')]:
  for k in ['triplet','pair']:
   assert frame.block.nunique()==len(frame)
   q.append(summary(frame[k],key,k,frame['n'if k=='triplet'else'n_pair'].sum()))
 for k in ['triplet','pair']:
  w=rc.pivot(index='block',columns='reference_class',values=k).dropna()
  z=rc[rc.block.isin(w.index)]
  q.append(summary(w['case']-w.control,'Case minus control',k,z['n'if k=='triplet'else'n_pair'].sum()))
  for nm in ('case','control'):
   q.append(summary(w[nm],'Within-source '+nm,k,z[z.reference_class.eq(nm)]['n'if k=='triplet'else'n_pair'].sum()))
 q=pd.DataFrame(q)
 ok=q.P.notna();q.loc[ok,'q']=st.false_discovery_control(q.loc[ok,'P'])
 save(q,'summary');print(q.to_string(index=False))
if __name__=='__main__':main()
