"""Exploratory matched expression and detection reference across all held-out programs."""
from screen import *
from scipy.spatial import cKDTree
NDEC=999
idx=pd.Index(read(A/'cells/genes.tsv').gene)
units=read(M/'units.tsv')
meas=load_npz(A/'cells/measured.npz').tocsr()
ban=np.isin(idx,list(set(genes)|masks))|idx.str.startswith('MT-')
def all_genes(u):
 U=pd.concat(u,ignore_index=True)
 mat=np.zeros((len(U),len(idx)),np.float32);pool=~ban
 for k,h in U.groupby('unit'):
  V=load_npz(F/'by_class'/f'{k}.npz')[h.unit_row.values]
  pool=pool&meas[units.index[units.unit.eq(k)][0]].toarray().ravel().astype(bool)
  mat[h.index]=np.log2(1+V.toarray()*1e6/h.mapped.values[:,None])
 mat=mat.reshape(3,-1,len(idx))
 assert np.isfinite(mat).all()
 # Match on within-lineage detection, mean log expression and spread, in rank space.
 X=np.concatenate([mat.mean(1),(mat>0).mean(1),mat.std(1)],axis=0).T
 C=stats.rankdata(X,axis=0)/len(X)
 pool=np.flatnonzero(pool)
 return mat,C,pool
def draw(rng,neighbors,pool):
 n,k=neighbors.shape
 out=np.empty((NDEC,n),dtype=int)
 for j,z in enumerate(neighbors):
  v=z[rng.integers(k,size=NDEC)]
  collision=(v[:,None]==out[:,:j]).any(1)
  while collision.any():
   v[collision]=z[rng.integers(k,size=collision.sum())]
   collision=(v[:,None]==out[:,:j]).any(1)
  out[:,j]=v
 return pool[out]
def run():
 d,xx,V=pd.read_pickle(P/'calc.pkl')
 z,y=select(xx,d)
 y=y[y.fold.eq('Held out')];y=y[y.groupby('code').code.transform('size')>=4]
 rng=np.random.default_rng(278010)
 tri=[];dist={}
 for key,sub in y.groupby(['project','tissue','partner']):
  I=sub.iloc[0];u,h=get(I)
  mat,C,pool=all_genes(u);tree=cKDTree(C[pool])
  K=[cov(t) for t in u]
  print(I.source,mat.shape,len(pool),flush=True)
  for row in sub.itertuples():
   code=row.code
   ids=idx.get_indexer(G[code]);assert min(ids)>=0
   neigh=tree.query(C[ids],k=60)[1]
   draw_idx=draw(rng,neigh,pool)
   delta=np.abs(C[draw_idx]-C[ids][None,:,:]).mean()
   Z_new=[]
   for i,k in enumerate(K):
    S=np.stack([mat[i][:,draw_idx[:,j::3]].mean(-1) for j in range(3)],axis=2)
    B,good=resid(S.reshape(len(k),-1),k)
    Z_new.append(B.reshape(S.shape))
   e=np.stack([cross(Z_new[i],Z_new[j]) for i,j in [(0,1),(0,2),(1,2)]],axis=1)
   mu=e.mean(1);obs=row.mean_r
   tri.append(dict(code=code,program=row.program,project=I.project,tissue=I.tissue,partner=I.partner,source=I.source,n=I.n,mean_r=obs,reference=mu.mean(),delta=obs-mu.mean(),lo=np.quantile(mu,.025),hi=np.quantile(mu,.975),mean_abs_rank_mismatch=delta))
   dist[I.source,code]=mu
 df=pd.DataFrame(tri);save(df,'matched_studies');pd.to_pickle(dist,P/'matched.pkl')
 rr=[]
 for code,o in df.groupby('code'):
  mu=np.stack([dist[k,code] for k in o.source]).mean(0)
  r,l,h,p=calc(o.delta);m=o.mean_r.mean()
  rr.append(dict(code=code,program=o.program.iloc[0],n=o.n.sum(),sources=len(o),mean_r=m,reference=mu.mean(),ref_low=np.quantile(mu,.025),ref_high=np.quantile(mu,.975),delta=r,lo=l,hi=h,p=p,p_decoy=(1+(mu>=m).sum())/(len(mu)+1)))
 r=pd.DataFrame(rr);r['q']=bh(r.p);r['q_decoy']=bh(r.p_decoy)
 save(r,'matched')
 print(r.sort_values('q').head(20).round(4).to_string(index=False))
if __name__=='__main__':run()
