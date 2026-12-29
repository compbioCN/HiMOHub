"""Create study-level standardized cross-products only. No participant data in the output."""
from pathlib import Path
import pandas as pd
import numpy as np
O=Path(__file__).resolve().parent
R=O.parents[2]/'response_endotypes/endotypes28'
x,s,_,_=pd.read_pickle(R/'private/data.pkl')
f,br,rho,bc,L,M=pd.read_pickle(R/'private/tree.pkl')
names=pd.read_table(R/'public/Gradient28_tree.tsv').set_index('signature').program.to_dict()
keys=[f[i]for ix in br.values()for i in ix]
b=[k for k,ix in br.items()for i in ix]
assert len(keys)==len(set(keys))==23
t=x[(x.split.isin(['Learning','Donors']))&x.project.map(lambda a:s[a][keys].notna().all().all())]
assert set(t.loc[t.held,'diagnosis']).isdisjoint(t.loc[~t.held,'diagnosis'])
rows=[]
for a in t.itertuples():
 y=s[a.project][keys].to_numpy()
 assert np.isfinite(y).all() and len(y)==a.n
 np.testing.assert_allclose(y.mean(0),0,atol=1e-7)
 C=y.T@y/len(y)
 np.testing.assert_allclose(C.diagonal(),1)
 for j,k in enumerate(keys):
  rows.append([a.project,a.diagnosis,a.split,a.site,a.n,names[k],b[j],*C[j]])
df=pd.DataFrame(rows,columns=['project','diagnosis','split','site','n','program','branch',*[names[k]for k in keys]])
df.to_csv(O/'cross_products.tsv',sep='\t',index=False,float_format='%.16g')
print(t.groupby('split').agg({'n':'sum','project':'nunique','diagnosis':'nunique'}))
