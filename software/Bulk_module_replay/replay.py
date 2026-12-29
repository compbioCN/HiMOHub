"""Recompute partial conjunction and overlap tests from an extract of the aggregate source tables."""
from pathlib import Path
import pandas as pd
import numpy as np
from scipy.stats import hypergeom,false_discovery_control as bh
P=Path(__file__).resolve().parent
def read(k):return pd.read_table(P/(k+'.tsv.gz'))
background={i:set(z.gene)for i,z in read('background').groupby('train')}
pg={i:set(z.gene)for i,z in read('programs').groupby('family')}
eff=read('effects');modules=read('weights')
base=eff[(eff.split=='discovery')&(eff.scenario=='Full')].set_index('module')
assert len(base)==442 and len(pg)==85 and len(background)==47
assert (eff.split!='discovery').sum()==1134*7
ans=[]
for (mid,t),d in eff.groupby(['module','scenario']):
 x=d[d.split!='discovery']
 assert x.block.nunique()==len(x) and base.loc[mid,'block'] not in set(x.block)
 one=np.sort(np.where(x.effect*base.loc[mid,'effect']>0,x.p/2,1-x.p/2))
 p=min(1.,one[1]*(len(x)-1)) if len(x)>=2 else 1.
 ans.append([mid,t,len(x),p])
z=pd.DataFrame(ans,columns=['module','scenario','studies','p'])
z['padj']=z.groupby('scenario').p.transform(bh)
pivot=z.pivot(index='module',columns='scenario',values='padj')
rows=[]
for mid,d in modules.groupby('module'):
 train=d.train.iloc[0];pool=background[train];core=set(d.gene);top=d.loc[d['rank']==1,'gene'].item()
 assert core<=pool and len(pool)==1500
 for name,genes in pg.items():
  g=pool&genes;match=core&g
  rows.append([mid,name,len(core),len(g),len(match),len(g-{top}),len(match-{top}),';'.join(sorted(match)),top])
pairs=pd.DataFrame(rows,columns='module program core eligible overlap eligible_trimmed overlap_trimmed symbols top_gene'.split())
assert len(pairs)==37570
for suffix,j in [('',0),('_trimmed',1)]:
 p=hypergeom.sf(pairs['overlap'+suffix]-1,1500-j,pairs['eligible'+suffix],pairs.core-j)
 assert np.isfinite(p).all()
 pairs['p'+suffix]=p
 pairs['padj'+suffix]=bh(p)
pairs['replication']=pairs.module.map(pivot.Full)
pairs['max_adjusted']=pairs.module.map(pivot.max(axis=1))
sel=pairs[(pairs.padj<.05)&(pairs.replication<.05)]
sub=sel[(sel.padj_trimmed<.05)&(sel.max_adjusted<.05)]
assert [(pivot.Full<.05).sum(),(pivot.max(axis=1)<.05).sum(),(pairs.padj<.05).sum(),len(sel),sel.program.nunique(),len(sub),sub.program.nunique()]==[38,29,135,11,6,8,3]
pairs.to_csv(P/'overlap_tests.tsv.gz',index=False,sep='\t')
z.to_csv(P/'replication_tests.tsv',index=False,sep='\t')
print('Verified 442 bulk modules, 1,134 held-out projections, 37,570 overlap tests, 11 matches to six programs and eight retained matches to three programs.')
