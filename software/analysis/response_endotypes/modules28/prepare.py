from pathlib import Path
import numpy as np,pandas as pd
from scipy.sparse import load_npz
from concurrent.futures import ThreadPoolExecutor
D=Path(__file__).resolve().parent;R=D.parents[1];A=R/'program_families/atlas';M=R/'reference_atlas/release';N=R/'program_discovery/discovery';F=A/'foundation'
P=D/'private';O=D/'public'
def read(x):return pd.read_table(x,dtype={'diagnosis_code':str,'unit':str,'donor':str},keep_default_na=False)
def save(df,n):df.to_csv(O/f'Module28_{n}.tsv',sep='\t',index=False,float_format='%.10g')
c=read(R/'cellular_landscape/landscape/catalog.tsv').set_index('signature')
def make():
 rows=np.load(M/'analysis_rows.npy',mmap_mode='r')
 assert len(rows)==23031807 and np.array_equal(rows,np.load(N/'population/archive_row.npy',mmap_mode='r'))
 h=read(F/'strata_clinical.tsv.gz');r=read(F/'all_rows_lineage.tsv.gz')
 assert h.n.sum()==23031807 and r.n.sum()==15742936
 h=h[(h.role=='donor_count')&(h.donor!='')&(h.tissue!='')&(h.modality=='cell')&(h.scale=='counts')].copy()
 h['fold']=np.where(h.block.isin(read(A/'membership.tsv').block),'Discovery','Held out')
 h['source']=h.project.str.split('/').str[-1].str[:12]
 h=h.rename(columns={'n':'total'}).drop(columns=['mapped']).sort_values(['total','uid'],ascending=[False,True]).drop_duplicates(['block','project','tissue','donor'])
 r=r[(r.n>=10)&(r.mapped>=5000)]
 x=h.merge(r,on=['uid','unit'],validate='1:m')
 L=['T','MonoMac','B','NK','Epithelial','Fibroblast','Endothelial']
 q=x[x.lineage.isin(L)].pivot(index='uid',columns='lineage',values='n').fillna(0)
 third=L[2:]
 q=q.query('T>0 and MonoMac>0').copy()
 pairs=h.merge(q[q[third].sum(axis=1)>0].reset_index(),on='uid')
 pairs=pairs[pairs.groupby(['project','tissue']).uid.transform('size')>=8]
 x=x[x.uid.isin(pairs.uid)&x.lineage.isin(L)].reset_index(drop=True)
 pairs.to_pickle(P/'pairs.pkl')
 groups=[]
 for (blk,proj,t),g in pairs.groupby(['block','project','tissue']):
  for l in third:
   a=g[g[l]>0]
   if len(a)>=8:
    groups.append(dict(fold=a.fold.iloc[0],block=blk,project=proj,source=a.source.iloc[0],tissue=t,partner=l,n=len(a),disease='|'.join(sorted(a.disease.unique())),dx='|'.join(sorted(set(a.diagnosis_code)-{''})),reference='|'.join(sorted(set(a.reference_class)-{''})),treatment='|'.join(sorted(set(a.treatment)-{''}))))
 groups=pd.DataFrame(groups).sort_values(['n','project','tissue','partner'],ascending=[False,True,True,True]);save(groups,'eligible')
 print(groups.drop_duplicates('block').drop(columns=['block','project']).sort_values('fold').to_string(index=False),flush=True)
 genes=sorted(set(sum([z.split('|') for z in c.genes],[])))
 ids=pd.Index(read(A/'cells/genes.tsv').gene).get_indexer(genes);assert ids.min()>=0
 meas=load_npz(A/'cells/measured.npz').tocsr()[:,ids];units=read(M/'units.tsv')
 Z=np.full((len(x),len(genes)),np.nan)
 def task(item):
  u,y=item
  avail=meas[units.index[units.unit.eq(u)][0]].toarray().ravel().astype(bool)
  m=load_npz(F/'by_class'/f'{u}.npz')[y.unit_row.values]
  np.testing.assert_allclose(m.sum(1).A1,y.mapped)
  Z[np.ix_(y.index,avail)]=np.log2(1+m[:,ids[avail]].toarray()*1e6/y.mapped.values[:,None])
 with ThreadPoolExecutor(6) as pool:list(pool.map(task,x.groupby('unit')))
 pd.to_pickle((x,Z,genes),P/'data.pkl')
 print(x.uid.nunique(),x.n.sum(),Z.shape)
if __name__=='__main__':make()
