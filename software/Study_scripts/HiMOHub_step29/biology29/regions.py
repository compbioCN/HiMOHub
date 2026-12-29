"""Two dimensions of regional inflammation. Keep the units of inference explicit."""
from base import *
import statsmodels.api as sm
from scipy.linalg import qr
import sys
sys.path.insert(0,str(V/'core28'))
import replicate as ext
ext.targets=genes
B=9999
keys=['IFN','S100']
rng=np.random.default_rng(29092)
def ci(draw):
 r=draw[1:]
 return dict(estimate=draw[0],lo=np.quantile(r,.025),hi=np.quantile(r,.975),p=min(1.,2*(1+min((r>=0).sum(),(r<=0).sum()))/len(draw)))
def score(x,ref,g):
 def norm(a):
  h=a.loc[ref]
  return (a-h.mean())/h.std(ddof=0)
 y=norm(x)
 z=norm(pd.DataFrame({k:y[v].mean(1) for k,v in g.items()}))
 assert np.isfinite(z).all().all()
 return z
def prep(exclude=False):
 t,m,x,y,b=pd.read_pickle(P/'clinical.pkl')
 ref=m.groupby('pid').nancy.transform('count').eq(0)
 cal=[x,y.loc[ref],b.loc[b.index.isin(m.loc[ref,'pid'])]]
 avail=set.intersection(*[set(df.columns[df.std(ddof=0)>0]) for df in cal])
 assert set(genes)==avail
 g={k:[a for a in gs if not exclude or not a.startswith('S100')] for k,gs in G.items()}
 X,Y,H=[score(a,c.index,g) for a,c in zip([x,y,b],cal)]
 a=t[['pid','visit_key','site','dx','injury']].join(X)
 d=m.dropna(subset='nancy')[['pid','visit_key','site','dx','injury']].join(Y)
 for name,j in [('IBDome',a),('MSCCR',d)]:
  assert not j.isna().any().any() and j.groupby('visit_key').pid.nunique().max()==1
  assert j.groupby('pid').dx.nunique().max()==1
 return a,d,H
def region(a):
 # Pool ordered pairs with equal weight per participant and visit, no repeated sites.
 c=a[['pid','visit_key']].drop_duplicates().groupby('pid').size()
 n=len(c)
 f=pd.get_dummies(a[['site','dx']],dtype=float)
 M=np.c_[f,a[keys]]
 A=[];C=[]
 for _,i in a.reset_index(drop=True).groupby('visit_key').indices.items():
  x=M[i];nsite=len(x)
  assert nsite>1
  A.append(x.T@x/nsite)
  C.append((np.outer(x.sum(0),x.sum(0))-x.T@x)/(nsite*(nsite-1)))
 j=a.groupby('visit_key').pid.first()
 def across(mm):
  X=np.stack([np.mean(np.asarray(mm)[ix],axis=0) for ix in j.groupby(j).indices.values()])
  return (boot@X.reshape(n,-1)).reshape(len(boot),M.shape[1],M.shape[1])
 boot=np.vstack([np.ones(n),rng.multinomial(n,np.full(n,1/n),size=B)])
 # Re-estimate anatomical effects and normalize variance at every resample.
 m=across(A);d=across(C)
 w=np.concatenate([-np.linalg.pinv(m[:,:-2,:-2],hermitian=True)@m[:,:-2,-2:],np.tile(np.eye(2),(len(m),1,1))],axis=1)
 v=((m@w)*w).sum(1);u=((d@w)*w).sum(1)
 r=u/v
 assert np.isfinite(r).all() and np.abs(r).max()<1
 assert np.allclose(np.mean((M@w[0])**2/a.groupby('visit_key').pid.transform('size').to_numpy()[:,None]/a.pid.map(c).to_numpy()[:,None],axis=0)*len(a),v[0])
 return dict(IFN=r[:,0],S100=r[:,1],IFN_minus_S100=r[:,0]-r[:,1])
def wls(l,y,xx):
 site=pd.get_dummies(l.site,dtype=float)
 X=pd.concat([l[xx],site],axis=1)
 X=X-X.groupby(l.visit_key).transform('mean')
 A=X.to_numpy()[:,len(xx):]
 idx=qr(A,mode='economic',pivoting=True)[2][:np.linalg.matrix_rank(A)]
 X=X.iloc[:,list(range(len(xx)))+[len(xx)+i for i in idx]]
 assert np.linalg.matrix_rank(X)==X.shape[1]
 z=l[y]-l.groupby('visit_key')[y].transform('mean')
 w=1/l.groupby('visit_key').pid.transform('size')/l.pid.map(l[['pid','visit_key']].drop_duplicates().groupby('pid').size())
 fit=sm.WLS(z,X,weights=w).fit(cov_type='cluster',cov_kwds={'groups':l.pid},use_t=True)
 return [(fit.params.iloc[j],*fit.conf_int().iloc[j],fit.pvalues.iloc[j]) for j in range(len(xx))]
def summary():
 local=[];anatomy=[];private=[]
 for filt,mask in [('Full',False),('Omit S100 genes',True)]:
  t,m,b=prep(mask)
  for name,d in [('IBDome',t),('MSCCR',m)]:
   unit=d.groupby(['pid','visit_key','dx','site'],as_index=False).mean(numeric_only=True)
   a=unit[unit.groupby('visit_key').site.transform('size')>1].copy()
   a['IFN_minus_S100']=a.IFN-a.S100
   if not mask: private.append((name,a))
   for dx,l in [('Both',a),*a.groupby('dx')]:
    if mask and dx!='Both':continue
    base=dict(study=name,dx=dx,mask=filt,people=l.pid.nunique(),visits=l.visit_key.nunique(),sites=len(l),discordant=l[l.groupby('visit_key').injury.transform('nunique')>1].pid.nunique())
    def save(test,k,val):
     local.append(dict(**base,test=test,program=k,**dict(zip(['estimate','lo','hi','p'],val))))
    for k in keys+['IFN_minus_S100']:
     save('Score on injury',k,wls(l,k,['injury'])[0])
    for k,v in zip(keys,wls(l,'injury',keys)):save('Joint injury on scores',k,v)
    if dx=='Both':
     for k,v in region(l).items():anatomy.append(dict(**base,program=k,**ci(v)))
 a=release(bh(pd.DataFrame(local)),'injury')
 print(a.query("dx=='Both'").round(5).to_string(index=False),flush=True)
 print(release(bh(pd.DataFrame(anatomy)),'regional').round(5).to_string(index=False),flush=True)
 pd.to_pickle(private,P/'region.pkl')
def rankboot(h,w):
 n=len(h)
 ii=np.vstack([np.arange(n),rng.integers(0,n,size=(B,n))])
 r=[]
 for part in np.array_split(ii,20):
  z=st.rankdata(np.stack([h,w],axis=2)[part],axis=1)
  z-=z.mean(axis=1,keepdims=True)
  z/=z.std(axis=1,keepdims=True)
  r.extend(z.prod(3).mean(1))
 r=np.array(r)
 assert np.isfinite(r).all()
 return dict(IFN=r[:,0],S100=r[:,1],IFN_minus_S100=r[:,0]-r[:,1])
def paired():
 t,m,b=prep()
 u=m.groupby(['pid','site'])[keys].mean().groupby(level=0).mean()
 q=b.index.intersection(u.index)
 sources=[('MSCCR',b.loc[q],u.loc[q])]
 measured=[]
 for tag,bl,bi in list(ext.array())+[('IBDverse '+k,ext.sc('blood',k),ext.sc('ileum',k)) for k in ['Total','T','MonoMac']]:
  j=bl.index.intersection(bi.index)
  usable=set.intersection(*[set(df.columns[df.loc[j].std(ddof=0)>0]) for df in [bl,bi]])
  g={k:sorted(set(v)&usable) for k,v in G.items()}
  for k,v in g.items():measured.append(dict(context=tag,program=k,n=len(v),target=len(G[k]),eligible=len(v)>=2*len(G[k])/3,genes='|'.join(v)))
  if all(len(v)>=2*len(G[k])/3 for k,v in g.items()):
   sources.append((tag,*[score(h.loc[j],j,g) for h in [bl,bi]]))
 release(measured,'matchedgenes')
 pd.to_pickle(sources,P/'paired.pkl')
 links=[]
 for tag,h,w in sources:
  assert h.index.equals(w.index) and h.index.is_unique
  for k,v in rankboot(h.to_numpy(),w.to_numpy()).items():
   links.append(dict(context=tag,people=len(h),program=k,**ci(v)))
 print(release(bh(pd.DataFrame(links)),'paired').round(5).to_string(index=False),flush=True)
if __name__=='__main__':summary();paired()
