"""Recompute panel precision in split counts and disjoint gene sets. No matrices exported."""
import sys
from stats55 import *
R=D.parents[1];C=R/'shared_response_figures/core'
sys.path.insert(0,str(C))
from inputs import sc,roster
assert len(np.load(R/'reference_atlas/release/analysis_rows.npy',mmap_mode='r'))==23031807
assert sc.x.modality.eq('cell').all()
arms=pd.read_table(C/'public/contrast_genes.tsv').query('eligible').copy()
a=pd.read_table(C/'public/contrast_sources.tsv')
# Create common designs for repeated splits with independent random ordering of genes.
genes=sorted(set('|'.join(arms.kept_1.tolist()+arms.kept_2.tolist()).split('|')))
gi=[sc.genes.index(k)for k in genes]
left=[];right=[]
for x in arms.itertuples():left.append([genes.index(k)for k in x.kept_1.split('|')]);right.append([genes.index(k)for k in x.kept_2.split('|')])
def panels(times):
 rng=np.random.default_rng(550710)
 # Same assignment across sources in a repetition. Re-use the ordering across pairs.
 key=rng.random((times,len(genes)))
 W=np.zeros((len(genes),times,len(arms),2,2),dtype='float64')
 for m,lists in enumerate([left,right]):
  for i,g in enumerate(lists):
   ranks=key[:,g].argsort(axis=1).argsort(axis=1)
   ranks[0]=np.arange(len(g))
   W[g,:,i,m,0]=((ranks.T%2)==0)
   W[g,:,i,m,1]=((ranks.T%2)==1)
 return W.reshape(len(genes),-1)
def unit(z,axis):return z/np.maximum(1e-9,np.linalg.norm(z,axis=axis,keepdims=True))
def score(y,M):
 # donors x repeats x pairs x 2 programs x 2 gene panels
 z=unit(M@stats.rankdata(y,axis=0),0).reshape(len(y),-1,54,2,2)
 return unit(np.stack([z[:,:,:,0]+z[:,:,:,1],z[:,:,:,0]-z[:,:,:,1]],axis=3),0)
def run():
 rng=np.random.default_rng(550248)
 T=100;A=panels(T+1);W=A[:,:54*4]
 rows=[];records=[];checks=[]
 for u in roster.itertuples():
  t,indices=sc.get(u)
  test=u.fold=='Held out'
  orig=a[a.block==u.block].set_index(['first','second'])
  z=[];r=[]
  for b,k in zip(t,indices):
   y=sc.Z[k][:,gi];ok=np.isfinite(y)
   X=sc.cov(b);M=np.eye(len(b))-X@np.linalg.pinv(X)
   V=ok@A
   sm=score(np.nan_to_num(y)@A/np.maximum(1,V),M)
   score_ok=(np.linalg.norm(sm,axis=0)>.99).all(axis=(2,3))
   valid=(V>=.8*A.sum(0)).all(0)&(((y>0)@A/np.maximum(V,1)).mean(0)>=.1)
   valid=valid.reshape(T+1,54,-1).all(2)&score_ok
   sm[:,~valid]=np.nan
   z.append(sm)
   if not test:continue
   depth=b.mapped.to_numpy().astype(int)
   exact=(2**np.nan_to_num(y)-1)*depth[:,None]/1e6
   N=np.rint(exact).astype(int);np.testing.assert_allclose(N,exact,atol=1e-6,rtol=0)
   keys=rng.binomial(N,.5,size=(T,*N.shape))
   den=keys.sum(-1)+rng.binomial(depth-N.sum(1),.5,size=(T,len(b)))
   subs=[]
   for counts,sizes in [(keys,den),(N-keys,depth-den)]:
    expr=np.log2(1+counts*1e6/sizes[:,:,None])
    vals=(expr@W/np.maximum(1,ok@W)).transpose(1,0,2).reshape(len(b),-1)
    subs.append(score(vals,M))
   r.append((subs[0]*subs[1]).sum(axis=0).mean(axis=0))
  for i,j in [(0,1),(0,2),(1,2)]:
   x=(z[i]*z[j][:,:,:,:,::-1]).sum(0).mean(-1)
   h=np.stack([(z[l][:,:,:,:,0]*z[l][:,:,:,:,1]).sum(0) for l in [i,j]],axis=2)
   for p,item in enumerate(arms.itertuples()):
    if (item.first,item.second)not in orig.index:continue
    records.append(np.concatenate([h[:,p],x[:,p,None,:]],axis=1))
    if i==0 and j==1:checks.append((u.source,u.fold,item.label_1,item.label_2))
    if not test: continue
    # Pool over gene panels and edges before applying the Spearman-Brown approximation.
    ri,rj=r[i][p],r[j][p]
    eff=(z[i][:,0,p]*z[j][:,0,p,:,::-1]).sum(0)
    rows.append([u.block,u.source,item.label_1,item.label_2,i,j,*((ri+rj)/2).mean(1),*eff.mean(1)])
  print(u.source,flush=True)
 # Original order iterates each edge and then pairs.
 q=np.full((1+T,len(roster),54,3,3,2),np.nan)
 ref=iter(records)
 for b,u in enumerate(roster.itertuples()):
  ix=a[a.block.eq(u.block)].set_index(['first','second'])
  for e in range(3):
   for p,item in enumerate(arms.itertuples()):
    if (item.first,item.second) in ix.index:q[:,b,p,e]=next(ref)
  for p,item in enumerate(arms.itertuples()):
   if (item.first,item.second) in ix.index:
    np.testing.assert_allclose(q[0,b,p,:,2].mean(0),ix.loc[(item.first,item.second),['intensity','bias']].values.astype(float),atol=1e-6)
 out=pd.DataFrame(rows,columns='block source first second l m split_i split_b raw_i raw_b'.split())
 for k in ['i','b']:
  half=out.groupby(['block','first','second'])['split_'+k].transform('mean')
  out['count_'+k]=2*half/(1+half)
  assert out['count_'+k].min()>.05,out['count_'+k].min()
  out['corrected_'+k]=out['raw_'+k]/out['count_'+k]
 save(out,'count_precision')
 fold=roster.fold.eq('Held out').to_numpy();assert fold.sum()==13
 gq=q[:,~fold,:,:,:2,:]
 train=np.nanmean(gq,1)
 test=q[:,fold][:,:,:,:,2,:]
 keep=np.isfinite(test).all(axis=(-2,-1))&np.isfinite(train).all(axis=(2,3,4))[:,None,:]
 test[~keep]=np.nan
 raw=np.nanmean(test,axis=(2,3)).mean(1)
 adj=np.nanmean(test*match(train)[:,None],axis=(2,3)).mean(1)
 v=pd.DataFrame(dict(repeat=np.arange(len(q)),eligible=keep.sum((1,2)),raw=raw[:,0]-raw[:,1],matched=adj[:,0]-adj[:,1]))
 np.testing.assert_allclose([v.raw.iloc[0],v.matched.iloc[0]],[.11677648,.03241784],atol=1e-6)
 save(v,'alternative_gene_splits')
 print(v.iloc[0],v.iloc[1:].describe(),flush=True)
if __name__=='__main__':run()
