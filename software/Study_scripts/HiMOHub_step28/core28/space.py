"""Test whether independent halves of each profile localize to adjacent spots."""
from bridge import *
from scipy.spatial import cKDTree
proxy=['LST1 CSF1R TYROBP AIF1 FCER1G','KRT8 KRT18 KRT19 EPCAM KRT14 KRT5','DCN COL1A1 COL1A2 PDGFRA','VWF PECAM1 CDH5 CLDN5','TRAC CD3D CD3E CD2','CD79A MS4A1 CD19 BANK1']
g={v.program:[k for k in v.genes.split('|') if k not in ' '.join(proxy).split()]for v in tree.itertuples()}
assert len(sum(g.values(),[]))==len(set(sum(g.values(),[])))
def unit(x):
 y=x-x.mean(axis=0);return y/np.maximum(1e-8,y.std(axis=0))
def run():
 rows=[];store=[];scope=[]
 for f in sorted((P/'space').glob('*.npz')):
  a=dict(np.load(f));r=[str(a[k])for k in ('src','study','donor','group','sec')]
  xy=np.c_[a['col'],np.sqrt(3)*a['row']]*.5
  x=pd.DataFrame(np.log1p(1e4*a['counts']/a['umi'][:,None]),columns=a['genes'])
  G=cKDTree(xy).sparse_distance_matrix(cKDTree(xy),3.01,output_type='coo_matrix')
  mask=(G.data>0)&(G.data<=1.01)
  scope.append(r+[len(x),int(mask.sum()/2)])
  if mask.sum()<40:continue
  p=np.c_[np.ones(len(x)),unit(np.log1p(a['umi'])),unit(np.log1p(a['det']))]
  q=np.column_stack([x[v.split()].mean(axis=1).fillna(0)for v in proxy])
  p=np.c_[p,unit(q)]
  score=[]
  for j in range(2):
   u={}
   for prog,genes in g.items():
    y=x[genes[j::2]].dropna(axis=1)
    if y.shape[1]<2 or (y.sum(axis=1)>0).sum()<5:continue
    u[prog]=unit(y.mean(1))
   y=pd.DataFrame(u,index=x.index)
   zz=[]
   for k in order:
    ix=tree.query('branch==@k').program
    gl=list(y.columns.intersection(ix))
    if len(gl)<np.ceil(.5*len(ix)):zz.append(np.zeros(len(x)));continue
    zz.append(unit(y[gl].mean(1).values))
   score.append(np.column_stack(zz))
  X=np.column_stack(score);V=unit(X-p@np.linalg.lstsq(p,X,rcond=None)[0])
  valid=(V.std(axis=0)>.9).reshape(2,-1).all(0)
  if not valid.any():continue
  store.append((r,xy,X,V,valid))
  for key,sel in [('Adjacent',mask),('Distant',(G.data>2.5)&(G.data<=3.01))]:
   if sel.sum()<40:continue
   v=unit(V[G.row[sel],:6]).T@unit(V[G.col[sel],6:])/sel.sum()
   h=(v+v.T)/2
   for i,k in enumerate(order):
    if valid[i]:
     alt=valid.copy();alt[i]=False
     rows.append(r+[key,k,h[i,i],h[i,alt].mean() if alt.sum()>=2 else np.nan])
 pd.to_pickle(store,P/'map.pkl')
 v=pd.DataFrame(rows,columns='source study subject state section band axis within between'.split())
 v.to_pickle(P/'sections.pkl')
 s=pd.DataFrame(scope,columns='source study subject state section spots edges'.split())
 output(s.groupby(['source','study','state']).agg(sections=('section','size'),units=('subject','nunique'),spots=('spots','sum'),edges=('edges','sum')).reset_index(),'spatial_scope')
 out=[]
 r=v[v.state.isin(['lesion','disease'])].groupby(['source','study','subject','band','axis'])[['within','between']].mean().unstack('band')
 r.columns=['_'.join(a)for a in r];r=r.reset_index();r['excess']=r.within_Adjacent-r.between_Adjacent;r['local']=r.within_Adjacent-r.within_Distant
 for (s,k),h in r.groupby(['source','axis']):
  for col in ['within_Adjacent','excess','local']:
   x=h[col].dropna()
   if len(x)<3:continue
   z=st.ttest_1samp(x,0)
   out.append([s,k,col,len(x),x.mean(),*z.confidence_interval(),z.pvalue])
 o=pd.DataFrame(out,columns='source axis test units mean lo hi p'.split());o['q']=st.false_discovery_control(o.p)
 output(o,'spatial')
 print(o[o.q<.05].round(4).to_string(index=False))
 print(o.query('test=="within_Adjacent"').pivot(index='axis',columns='source',values='mean').round(3))
if __name__=='__main__':run()
