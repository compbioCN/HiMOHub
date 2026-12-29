"""Retrieve corrected high-confidence donor projections, no cell identities leave the machine."""
from pathlib import Path
import pandas as pd, numpy as np,itertools
D=Path(__file__).resolve().parent
R=D.parents[1]
C=R/'shared_response_figures/core'
assert len(np.load(R/'reference_atlas/release/analysis_rows.npy',mmap_mode='r'))==23031807
a=pd.read_table(C/'public/contrast_sources.tsv')
v=pd.read_pickle(C/'private/contrast.pkl')
out=[]
for r in a.itertuples():
 d,s=v[r.block,r.first,r.second]
 z=np.stack((s,d))
 assert z.shape==(2,3,r.donors,2)
 np.testing.assert_allclose(np.linalg.norm(z,axis=2),1,atol=1e-7)
 h=(z[:,:,:,0]*z[:,:,:,1]).sum(2)
 cross=[]
 for l,m in [(0,1),(0,2),(1,2)]:
  c=(z[:,l]*z[:,m,:,::-1]).sum(1).mean(1)
  cross.append(c)
  out.append([r.block,r.source,r.tissue,r.split,r.donors,r.label_1,r.label_2,l,m,*h[:,l],*h[:,m],*c])
 np.testing.assert_allclose(np.mean(cross,axis=0),[r.intensity,r.bias],atol=1e-8)
a=pd.DataFrame(out,columns='block source tissue split n first second l m iL bL iM bM intensity bias'.split())
a.to_csv(D/'covariance.tsv.gz',sep='\t',index=False,float_format='%.12g')
print(a.shape)
for s,d in a.groupby('split'):
 h=d.groupby(['first','second','l'])[['iL','bL']].mean()
 print(s,h.describe(),d.groupby(['first','second'])[['iL','bL','iM','bM']].mean().describe())
 print(d.groupby(['first','second']).apply(lambda x:pd.Series({'i':x[['iL','iM']].to_numpy().mean(),'b':x[['bL','bM']].to_numpy().mean()}),include_groups=False).describe())
