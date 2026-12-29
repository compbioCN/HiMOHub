from subtests import *
from collections import defaultdict
rng=np.random.default_rng(15145)
reps=9999
def shuffle(Q):
 I=np.broadcast_to(np.arange(len(Q)),(reps,len(Q))).copy()
 for _,ix in Q.reset_index(drop=True).groupby(['reference_class','diagnosis_code','treatment']).indices.items():
  I[:,ix]=rng.permuted(I[:,ix],axis=1)
 return I
def compare(B,k,values):
 arr=np.stack(values)
 obs=arr[:,0].mean();null=arr[:,1:].mean(0)
 p=(1+np.sum(abs(null)>=abs(obs)-1e-10))/(len(null)+1)
 B.append({**k,'sources':len(arr),'observed':obs,'null_mean':null.mean(),'null_low':np.quantile(null,.025),'null_high':np.quantile(null,.975),'p_shuffle':p})
def tri():
 d,xx,V=pd.read_pickle(P/'calc.pkl')
 z,y=select(xx,d);s=y[y.fold.eq('Held out')]
 out=defaultdict(list)
 for key,sub in s.groupby(['project','tissue','partner']):
  U,H=get(sub.iloc[0])
  A=np.tile(np.arange(len(U[0])),(reps,1))
  idx=[A,shuffle(U[0]),shuffle(U[0])]
  for row in sub.itertuples():
   Z=V[key+(row.code,)]
   s=0
   for i,j in [(0,1),(0,2),(1,2)]:
    M=Z[i]@(np.ones((3,3))-np.eye(3))@Z[j].T
    s=s+M[idx[i],idx[j]].sum(1)/18.
   out[row.code].append(np.r_[row.mean_r,s])
 rows=[]
 for code,t in out.items():
  if len(t)>=4:compare(rows,dict(code=code,program=c.loc[code,'short']),t)
 y=pd.DataFrame(rows);y['q_shuffle']=bh(y.p_shuffle);save(y,'triad_shuffle')
 print(y.sort_values('p_shuffle').head(10).to_string(index=False))
def sub():
 Y,C=compute2(q,v,g)
 out=defaultdict(list)
 for I in roster.itertuples():
  if I.fold!='Held out':continue
  sel=q[q.block.eq(I.block)]
  for l,h1 in sel[sel.lineage.eq('T')].groupby('cluster'):
   for r,h2 in sel[sel.lineage.eq('MonoMac')].groupby('cluster'):
    ix=h1.reset_index().merge(h2.reset_index(),on='uid')
    if len(ix)<8:continue
    h=[ix.index_x.to_numpy(),ix.index_y.to_numpy()]
    A=shuffle(q.loc[h[0]])
    z=[resid(np.nan_to_num(Y[t]),cov(q.loc[t]))[0] for t in h]
    for a,b,value in estimate(h,Y,C,q):
     i=names.index(a);j=names.index(b);K=np.zeros((6,6))
     if i==j:K[2*i,2*i+1]=K[2*i+1,2*i]=.5
     else:
      K[2*i:2*i+2,2*j:2*j+2]=.125
      K=K+K.T
     M=z[0]@K@z[1].T
     assert abs(M.trace()-value)<1e-8
     null=M[np.arange(len(ix))[None,:],A].sum(1)
     out[l,r,a,b].append(np.r_[value,null])
 rows=[]
 for (l,r,a,b),vals in out.items():
  if len(vals)>=4:compare(rows,dict(T_id=l,MonoMac_id=r,first=a,second=b),vals)
 y=pd.DataFrame(rows);y['q_shuffle']=bh(y.p_shuffle);save(y,'subtype_shuffle')
 b1=read(O/'Module28_subtypes.tsv').query('fold=="Held out"')
 matches=y.merge(b1,on=['T_id','MonoMac_id','first','second','sources'])
 assert len(matches)==len(y)==len(b1)
 np.testing.assert_allclose(matches.observed,matches.mean_r,atol=1e-8)
 print(matches.query('q<.05').to_string(index=False))
if __name__=='__main__':tri();sub()
