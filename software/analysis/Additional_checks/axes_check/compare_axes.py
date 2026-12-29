"""Repeat the post hoc bulk comparison from study-level correlation matrices.
Run with Python, numpy, pandas, scipy. No external data or network required.
"""
from pathlib import Path
import pandas as pd
import numpy as np
from scipy import stats
O=Path(__file__).resolve().parent
def read():
 d=pd.read_table(O/'cross_products.tsv')
 names=d.columns[7:].tolist()
 assert len(names)==23 and d.project.nunique()==43
 assert all(list(t.program)==names for _,t in d.groupby('project'))
 roster=d.iloc[::23,:5].reset_index(drop=True)
 C=d[names].to_numpy().reshape(-1,23,23)
 np.testing.assert_allclose(C,C.transpose(0,2,1),atol=1e-10)
 np.testing.assert_allclose(C.diagonal(axis1=1,axis2=2),1,atol=1e-7)
 idx=roster.split.eq('Learning')
 assert sum(idx)==29 and roster.loc[~idx,'n'].sum()==1334
 weights=(1/roster.groupby(['split','diagnosis']).project.transform('size'))*idx
 cats=pd.get_dummies(roster.diagnosis.where(~idx),dtype=float)
 return roster,C,np.eye(5)[pd.factorize(d.branch.iloc[:23])[0]],np.asarray(weights/weights.sum()),(cats/cats.sum()).T
roster,C,A,w,test=read()
def fit(X,y,pc1=False):
 # X and y are within-study adjusted cross-products X'X/n and X'y/n.
 R=np.einsum('s,bsij->bij',w,X)
 v=np.einsum('s,bsi->bi',w,y)
 if pc1:
  a=np.linalg.eigh(R)[1][:,:,-1]
  slope=a*(a*v).sum(1)[:,None]/np.einsum('bi,bij,bj->b',a,R,a)[:,None]
 else:slope=np.linalg.solve(R,v[...,None])[...,0]
 # The standardized target has mean zero and mean squared value one.
 return 2*np.einsum('bi,bsi->bs',slope,y)-np.einsum('bi,bsij,bj->bs',slope,X,slope)
def score(P,i,first=False):
 # Drop target i before computing a single predictor.
 P=P.copy()
 P[:,i,:]=0
 T=P.transpose(0,2,1)[:,None]
 X=T@(C[None]@P[:,None])
 std=X.diagonal(axis1=-1,axis2=-2)**.5
 assert std.min()>1e-9
 cross=np.einsum('sj,bjk->bsk',C[:,i,:],P)/std
 return fit(X/std[...,None]/std[:,:,None,:],cross,first)
def pca(i):
 # Fit five axes directly to the remaining program scores in the learning diseases.
 ix=np.delete(np.arange(23),i)
 L=np.linalg.eigh(np.einsum('s,sij->ij',w,C)[np.ix_(ix,ix)])[1][:,-5:]
 P=np.zeros((1,23,5));P[0,ix,:]=L
 return score(P,i)[0]
def run():
 rng=np.random.default_rng(12471)
 num=1999
 shuffle=np.stack([rng.permutation(A,axis=0)for _ in range(num)])
 random=np.zeros((num,len(w)))
 obs=[]
 for i in range(23):
  obs.append([score(A[None],i)[0],score(A[None],i,True)[0],pca(i)])
  for j in range(0,num,64):
   random[j:j+64]+=score(shuffle[j:j+64],i)/23
 v=np.stack(obs).mean(0)
 rand=random@test.values.T
 out=test.copy().iloc[:,:0]
 out.index.name='Disease'
 out['Records']=test.gt(0).values.astype(int)@roster.n.to_numpy()
 out['Sources']=test.gt(0).sum(1)
 for name,r in zip(['Five branches','First PC of branches','Five PCs of programs'],v):out[name]=test.values@r
 out['Mean random grouping']=rand.mean(0)
 out.to_csv(O/'by_disease.tsv',sep='\t',float_format='%.12g')
 results=[]
 for label in out.columns[3:]:
  diff=out['Five branches']-out[label];t=stats.ttest_1samp(diff,0)
  results.append([label,out['Five branches'].mean(),out[label].mean(),len(diff),sum(diff>0),diff.mean(),*t.confidence_interval(),t.pvalue])
 stats_df=pd.DataFrame(results,columns=['comparison','branch_mean','other_mean','diseases','higher','gain','lower','upper','P'])
 stats_df['q']=stats.false_discovery_control(stats_df.P)
 stats_df.to_csv(O/'contrasts.tsv',sep='\t',index=False,float_format='%.12g')
 z=rand.mean(1)
 pd.DataFrame({'draw':np.arange(1,num+1),'mean_R2':z}).to_csv(O/'random.tsv',sep='\t',index=False,float_format='%.12g')
 print(out.round(4).to_string());print(stats_df.to_string(index=False))
 print('random mean, quantiles, fraction at least observed with add-one',z.mean(),np.quantile(z,[.025,.5,.975]),(1+(z>=out['Five branches'].mean()).sum())/(num+1))
if __name__=='__main__':run()
