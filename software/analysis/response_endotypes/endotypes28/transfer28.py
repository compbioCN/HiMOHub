"""External projection and comparison with discrete groups; no outcome labels used."""
from tree import *
from sklearn.cluster import KMeans
from sklearn.metrics import adjusted_rand_score
from scipy.spatial.distance import cdist
x,s,g,m=pd.read_pickle(Q/'data.pkl')
f,br,rho,bc,L,M=pd.read_pickle(Q/'tree.pkl')
branches={a:[f[i]for i in ix]for a,ix in br.items()}
keys=sum(branches.values(),[])
assert len(keys)==23
assert len(set(sum([tx.U[a]for a in keys],[])))==sum(len(tx.U[a]) for a in keys)
Ks=range(2,7)
def value(t,skip=None):
 z0={}
 for name,bb in branches.items():
  eligible=t[[u for u in bb if u!=skip]].dropna(axis=1)
  z0[name]=z(eligible.mean(axis=1)) if len(eligible.columns)>=2 else pd.Series(np.nan,index=t.index)
 return pd.DataFrame(z0)
def items(skip=None):
 arr={}
 for a in x.itertuples():
  t=s[a.project]
  if skip is not None and t[skip].isnull().any():continue
  v=value(t,skip)
  if v.isna().any().any():continue
  arr[a.project]=v
 return arr
def stack(xx,arr,skip=None):
 x0=xx[xx.project.isin(arr)]
 nj=x0.groupby('diagnosis').n.transform('size')
 parts=[arr[k] for k in x0.project]
 X=np.vstack([u.to_numpy()for u in parts])
 W=np.repeat((1/x0.n/nj).to_numpy(),x0.n.to_numpy())
 assert np.isfinite(X).all() and np.isclose(W.sum(),x0.diagnosis.nunique())
 if skip is None:return x0,X,W
 Y=np.concatenate([s[k][skip].to_numpy()for k in x0.project]);assert np.isfinite(Y).all()
 return x0,X,W,Y
def fit(X,W,k):
 return KMeans(k,random_state=457,n_init=20).fit(X,sample_weight=W)
def rec():
 fits=[];obs=[];weights=[];testing=[]
 for skip in keys:
  arr=items(skip);train,X,W,Y=stack(x[~x.held],arr,skip)
  slope=np.linalg.solve(X.T@(X*W[:,None]),X.T@(Y*W))
  # PCA fitted in the learning set with the same sample weights as clustering.
  pc=np.linalg.eigh(X.T@(X*W[:,None]))[1][:,-1]
  pc=pc*(np.sum((X@pc)*Y*W)/np.sum(W*(X@pc)**2))
  # Secondary single-axis benchmark with the branch of the withheld program.
  origin=[i for i,b in enumerate(branches.values()) if skip in b][0]
  within=np.zeros(len(pc));within[origin]=np.sum(X[:,origin]*Y*W)/np.sum(W*X[:,origin]**2)
  cluster={k:fit(X,W,k) for k in Ks}
  v={k:np.bincount(c.labels_,weights=W*Y)/np.bincount(c.labels_,weights=W) for k,c in cluster.items()}
  for k,c in cluster.items():
   for i,row in enumerate(c.cluster_centers_):
    weights.append([names[skip],k,i,*row,v[k][i]])
  weights.append([names[skip],0,np.nan,*slope,np.nan])
  weights.append([names[skip],-1,np.nan,*pc,np.nan])
  weights.append([names[skip],-2,np.nan,*within,np.nan])
  for a in x.loc[x.held&x.project.isin(arr)].itertuples():
   A=arr[a.project].to_numpy();B=s[a.project][skip].to_numpy()
   est={'Continuous':A@slope,'First PC':A@pc,'Same branch':A@within} | {str(k)+' groups':v[k][c.predict(A)] for k,c in cluster.items()}
   for kind,U in est.items():
    R=1-np.mean((B-U)**2)
    obs.append([a.split,a.project,a.diagnosis,a.site,a.n,names[skip],kind,R,len(train),train.n.sum(),train.diagnosis.nunique()])
  print(skip,len(train),len(arr)-len(train),flush=True)
 out(pd.DataFrame(weights,columns=['omitted','groups','class',*branches,'prediction']),'models')
 base=out(pd.DataFrame(obs,columns='split project diagnosis site n omitted model r2 train_sources train_n train_diseases'.split()),'withheld')
 source=base.groupby(['split','project','diagnosis','model','n'],as_index=False).agg(value=('r2','mean'),targets=('omitted','size'))
 disease=source.groupby(['split','diagnosis','model'],as_index=False).agg(value=('value','mean'),sources=('project','size'),observations=('n','sum'))
 disease['continuous']=disease.set_index(['split','diagnosis']).index.map(disease[disease.model=='Continuous'].set_index(['split','diagnosis']).value.to_dict())
 disease['difference']=disease.continuous-disease.value
 out(disease,'projection')
 for (split,model),u in disease.groupby(['split','model']):
  metric=u.value if model=='Continuous' else u.difference
  testing.append([split,model,u.sources.sum(),u.observations.sum(),u.value.mean(),*tests(metric)])
 t=pd.DataFrame(testing,columns='split model sources n r2 diseases gain lo hi p'.split());t['q']=t.groupby(t.model.isin(['First PC','Same branch'])).p.transform(bh);out(t,'comparison');print(t.round(4).to_string(index=False))
def stability():
 arr=items()
 learn,X,W=stack(x[~x.held],arr)
 evald=x.loc[x.held&x.project.isin(arr)]
 pd.to_pickle({a.project:value(s[a.project]) for a in x.itertuples()},Q/'branch_scores.pkl')
 print('eligible disease panels',learn.diagnosis.nunique(),len(learn),learn.n.sum(),evald.groupby('split').agg({'diagnosis':'nunique','n':'sum','project':'nunique'}))
 test={a.project:arr[a.project].to_numpy() for a in evald.itertuples()}
 mats={dx:stack(learn[learn.diagnosis!=dx],arr)[1:] for dx in sorted(set(learn.diagnosis))}
 aris=[];nulls=[];centers=[];rng=np.random.default_rng(134)
 for k in Ks:
  cl=fit(X,W,k)
  for i,t in enumerate(cl.cluster_centers_):
   centers.append([k,i,*t,int((cl.labels_==i).sum())])
  for dx,(Y,P0) in mats.items():
   cl2=fit(Y,P0,k)
   for a in evald.itertuples():
    data=test[a.project]
    aris.append([a.split,k,dx,a.project,a.diagnosis,adjusted_rand_score(cl.predict(data),cl2.predict(data))])
  for a in evald.itertuples():
   A=test[a.project]
   def gain(X):
    return 1-cdist(X.reshape(-1,5),cl.cluster_centers_,'sqeuclidean').min(axis=1).reshape(X.shape[:-1]).mean(-1)/5
   obs=gain(A);null=[]
   for j in range(10):
    Z=rng.multivariate_normal(np.zeros(5),A.T@A/len(A),size=(100,len(A)))
    null.extend(gain((Z-Z.mean(1,keepdims=True))/Z.std(1,keepdims=True)))
   nulls.append([a.split,k,a.project,a.diagnosis,len(A),obs,np.mean(null),obs-np.mean(null),(1+np.sum(np.array(null)>=obs))/(1+len(null))])
 a=out(pd.DataFrame(aris,columns='split groups omitted project diagnosis ARI'.split()),'stability')
 b=pd.DataFrame(nulls,columns='split groups project diagnosis n observed gaussian excess p'.split())
 b['q']=bh(b.p);out(b,'groups');out(pd.DataFrame(centers,columns=['groups','cluster',*branches,'size']),'centres')
 zz=[]
 for (split,k),h in b.groupby(['split','groups']):
  ari=a[(a.split==split)&(a.groups==k)].groupby('diagnosis').ARI.mean().mean()
  yy=h.groupby('diagnosis').excess.mean()
  zz.append([split,k,len(h),h.n.sum(),ari,*tests(yy)])
 u=pd.DataFrame(zz,columns='split groups sources observations ARI diagnoses excess lo hi p'.split())
 u['q']=bh(u.p);out(u,'discreteness');print(u.round(4).to_string(index=False))
if __name__=='__main__':
 rec();stability()
