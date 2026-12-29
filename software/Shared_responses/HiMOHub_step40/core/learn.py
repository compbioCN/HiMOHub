from inputs import *
G,f,scores=pd.read_pickle(P/'views.pkl');idx=[G.index(k) for k in f];L=len(f)
def getblock(block,design='All',triad=False):
 a,ok=scores[block,design];ok=ok[:3 if triad else 2,idx].all(0)
 return a[:,:,idx],ok
def crossMatrix(a,ok):
 x,y=a[:2]
 # Same weights for both cell types, with equal weight for the two gene allocations.
 raw=.5*(x[:,:,0].T@y[:,:,1]+x[:,:,1].T@y[:,:,0])
 proj=np.diag(ok.astype(float))-np.outer(ok,ok)/ok.sum()
 return proj@((raw+raw.T)/2)@proj
def learn(A):
 v,w=np.linalg.eigh(A.mean(0))
 w=w[:,::-1]; w*=np.sign(w[np.abs(w).argmax(0),np.arange(w.shape[1])])[None,:]
 return v[::-1],w
def projected(a,ok,W):
 w=ok[:,None]*W
 w=w-ok[:,None]*w.sum(0)/ok.sum()
 z=np.einsum('lnph,pk->lnkh',a,w)
 length=np.linalg.norm(z,axis=1,keepdims=True)
 return z/np.maximum(length,1e-12)
def edges(z):
 return np.array([(z[i]*z[j,:,:,::-1]).sum(0).mean(-1)for i,j in ((0,1),(0,2),(1,2))])
def fit():
 train=roster.query('fold=="Discovery"')
 X=np.stack([crossMatrix(*getblock(i))for i in train.block])
 v,W=learn(X)
 K=4
 main=W[:,:K]
 print(v[:9])
 print(pd.DataFrame(main,index=[names[k] for k in f]).round(3).to_string())
 rng=np.random.default_rng(41139)
 sim=[];rnd=[]
 for b in range(1000):
  vi,wi=learn(X[rng.integers(len(X),size=len(X))])
  sm=np.abs(wi[:,:K].T@main)
  sim.append([*np.diag(sm),np.mean(sm**2)*K])
  t=[]
  for i in train.block:
   a,ok=getblock(i);a=a.copy();a[1]=a[1][rng.permutation(a.shape[1])]
   t.append(crossMatrix(a,ok))
  rnd.append(learn(np.stack(t))[0][:K])
 sim=np.stack(sim);rnd=np.stack(rnd)
 d=pd.DataFrame(dict(eigenvalue=v[:K],null95=np.quantile(rnd,.95,axis=0),similarity=np.median(sim[:,:K],axis=0),p05=np.quantile(sim[:,:K],.05,axis=0),p95=np.quantile(sim[:,:K],.95,axis=0)))
 print(d)
 d['rank']=np.arange(1,K+1);save(d,'eigenvalues')
 pd.to_pickle((f,main,v,sim,rnd),P/'training.pkl')
if __name__=='__main__':fit()
