"""Direct paired contrast for the FOXP3–VCAN IFN correlation versus remaining T and monocytes/macrophages."""
from subtests import *
J=[genes.index(k) for k in g]
def counts(Q,W):
 return np.rint(np.expm1(np.log(2)*W)*Q.mapped.values[:,None]*1.e-6)
def target(l,cl,ids):
 t=x[x.lineage.eq(l)].reset_index().set_index('uid').loc[ids].reset_index()
 a=q[q.cluster.eq(cl)].reset_index().set_index('uid').loc[ids].reset_index()
 m=Z[t['index'].values][:,J];w=v[a['index'].values]
 B=counts(t,m)-counts(a,w)
 assert np.nanmin(B)>=0
 t['mapped']-=a.mapped;t['n']-=a.n
 with np.errstate(invalid='ignore'):
  X=np.log2(1+B*1.e6/np.maximum(1,t.mapped.values[:,None]))
 return a,t,w,X
def score(Q,V,mask):
 A,C=compute2(Q,V,g)
 yy=A[mask][:,4:];cc=C[mask][:,4:]
 if not np.isfinite(yy).all() or np.min(cc.mean(0))<.1:return
 R,ok=resid(yy,cov(Q.loc[mask]))
 if ok.all():return R
def corr(A,B):
 return (A*B[:,::-1]).sum()*.5
out=[];dat=[]
for I in roster.itertuples():
 if I.fold=='Set aside':continue
 sel=q[q.block.eq(I.block)]
 ids=sorted(set(sel[sel.cluster.eq('T.09')].uid)&set(sel[sel.cluster.eq('MonoMac.01')].uid))
 if len(ids)<8:continue
 A,t,V,W=target('T','T.09',ids);B,m,C,D1=target('MonoMac','MonoMac.01',ids)
 all_ok=np.full(len(A),True)
 if len(A)-np.linalg.matrix_rank(cov(A))>=3:
  R,S=score(A,V,all_ok),score(B,C,all_ok)
  if R is not None and S is not None:
   for j,uid in enumerate(ids):dat.append(dict(fold=I.fold,source=I.source,uid=uid,T_first=R[j,0],T_second=R[j,1],M_first=S[j,0],M_second=S[j,1]))
 mask=((t.n>=10)&(m.n>=10)&(t.mapped>=5000)&(m.mapped>=5000)).values
 if mask.sum()<8 or min(mask.sum()-np.linalg.matrix_rank(cov(Q.loc[mask])) for Q in [A,t,B,m])<3:continue
 R,S,U,W1=score(A,V,mask),score(B,C,mask),score(t,W,mask),score(m,D1,mask)
 if any(j is None for j in [R,S,U,W1]):continue
 out.append(dict(fold=I.fold,source=I.source,project=I.project,tissue=I.tissue,n=mask.sum(),target=corr(R,S),other_T=corr(U,S),other_myeloid=corr(R,W1),other_both=corr(U,W1)))
pd.DataFrame(dat).to_csv(P/'residuals.tsv',sep='\t',index=False)
res=pd.DataFrame(out)
save(res,'comparison_studies')
print(res.round(3).to_string(index=False))
rr=[]
for f,h in res.groupby('fold'):
 for key in ['other_T','other_myeloid','other_both']:
  a,l,u,p=calc(h.target-h[key]);rr.append(dict(fold=f,comparison=key,n=h.n.sum(),sources=len(h),target=h.target.mean(),other=h[key].mean(),delta=a,lo=l,hi=u,p=p))
b=pd.DataFrame(rr);b['q']=b.groupby('fold').p.transform(bh);save(b,'comparison');print(b.round(3).to_string(index=False))
