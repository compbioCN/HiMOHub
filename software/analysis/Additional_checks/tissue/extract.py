"""Create non-identifying paired source summaries from cellular landscape cached counts.
Pass the folder containing reference_atlas and the other analysis modules.
"""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
R=Path(sys.argv[1]).resolve()
P=R/'cellular_landscape/core27/private'
O=Path(__file__).parent
sel=np.load(R/'reference_atlas/release/analysis_rows.npy',mmap_mode='r')
assert len(sel)==23031807 and np.array_equal(sel,np.load(R/'program_discovery/discovery/population/archive_row.npy',mmap_mode='r'))
f=pd.read_table(R/'program_families/atlas/families.tsv')
c=pd.read_table(R/'cellular_landscape/landscape/catalog.tsv').set_index('signature').loc[f.family].reset_index()
assert (f.genes.values==c.genes.values).all()
keep=~f.sex_flag.values
assert keep.sum()==82
names=c.short.values[keep]
orgs=['Gut','Skin','Lung']
lineages=['Epithelial','T','MonoMac']
m,_,_=pd.read_pickle(P/'blocks.pkl')
xmap=m.drop_duplicates('block').set_index('block').projects.to_dict()
result=[];ids=set()
for version in ['donors','blocks']:
 h,a,b=pd.read_pickle(P/(version+'.pkl'));paired=version=='donors'
 thr=10 if paired else 100
 keys=['organ','block']+(['donor']if paired else [])
 q=h[h.organ.isin(orgs)&h.lineage.isin(lineages)&h['count'].ge(thr)&~h.block.isin(ids)].copy()
 q['row']=q.index
 mat=q.pivot(index=keys,columns='lineage',values='row')[lineages].dropna().astype(int)
 for (organ,src),z in mat.groupby(level=[0,1]):
  if paired and len(z)<5:continue
  assert src not in ids
  ids.add(src)
  ij=z.values
  v=b[ij][:,:,keep];y=a[ij][:,:,keep]/np.maximum(v,1)
  ok=(v.min(axis=1)>=thr)&(y[:,0,:]+y[:,2,:]>0)&(y[:,1,:]+y[:,2,:]>0)
  req=max(5,int(np.ceil(.75*len(z)))) if paired else 1
  for j in np.where(ok.sum(axis=0)>=req)[0]:
   u=y[ok[:,j],:,j]
   e,t,m=u.T
   result.append(['Matched' if paired else 'Additional',organ,src,xmap[src],names[j],len(z) if paired else None,len(u) if paired else None,
                  np.mean(e/(e+m)),np.mean(t/(t+m))])
df=pd.DataFrame(result,columns=['panel','tissue','source','projects','program','donors','scored','E','T'])
df.to_csv(O/'allocation.tsv',sep='\t',index=False,float_format='%.12g')
print(df.drop_duplicates('source').groupby(['panel','tissue']).agg(sources=('source','size'),donors=('donors','sum')))
print(df.groupby(['panel','source']).size().groupby(level=0).describe())
