from extract import *
import scipy.stats as st
from scipy.cluster.hierarchy import linkage, fcluster, leaves_list
from scipy.spatial.distance import squareform
def means(v,axis=0):
 a=np.asarray(v)
 n=np.isfinite(a).sum(axis=axis)
 return np.nansum(a,axis=axis)/np.where(n==0,np.nan,n)
def tests(vals):
 a=np.array(vals);a=a[np.isfinite(a)]
 if len(a)<3:return [len(a)]+[np.nan]*4
 r=st.ttest_1samp(a,0)
 return [len(a),a.mean(),*r.confidence_interval(),r.pvalue]
def bh(p):
 p=p.copy()
 p[p.notna()]=st.false_discovery_control(p.dropna())
 return p
def tree(M):
 return linkage(squareform(1-M,checks=False),method='average',optimal_ordering=True)
def branch_stats(C,ix):
 inside=C[np.ix_(ix,ix)]; pairs=inside[np.triu_indices(len(ix),1)]
 if np.isfinite(pairs).sum()==0:return [0,np.nan,np.nan,np.nan]
 a=np.nanmean(pairs)
 off=C[np.ix_(ix,np.setdiff1d(np.arange(len(C)),ix))]
 return [np.isfinite(pairs).sum(),a,np.nanmean(off),a-np.nanmean(off)]
def run():
 x,s,g,m=pd.read_pickle(Q/'data.pkl')
 cov=pd.read_table(P/'Gradient28_assays.tsv')
 d=x.loc[~x.held];v=x[x.donors]
 frac=cov.query('split=="Learning"').groupby('signature').scored.mean()
 f=sorted([i for i in frac.index if frac[i]>=.8 and i not in tx.sex])
 rng=np.random.default_rng(58232)
 rho={a:s[a][f].corr(method='spearman').values for a in x.project}
 C=np.asarray([means([rho[k] for k in h.project])for _,h in d.groupby('diagnosis')])
 M=means(C)
 L=tree(M);order=leaves_list(L);members=fcluster(L,.8,criterion='distance')
 bc=[]
 for i in range(1000):
  B=means(C[rng.integers(len(C),size=len(C))])
  b=fcluster(linkage(squareform(1-np.nan_to_num(B),checks=False),method='average'),.8,criterion='distance')
  bc.append(np.equal.outer(b,b))
 bc=np.mean(bc,0)
 labels={'PF026':'CA2 and PLVAP','PF042':'ITLN2 and PDPN','PF011':'S100 and complement','PF001':'Early stress','PF009':'Cytotoxic and CD1'}
 br={name:np.where(members==members[f.index(k)])[0]for k,name in labels.items()}
 assert sum(len(ix)for ix in br.values())==len(set(np.hstack(list(br.values()))))==sum(Counter(members)[j]>=3 for j in members)
 bmap={f[i]:nm for nm,a in br.items() for i in a}
 print({k:[names[f[i]] for i in v] for k,v in br.items()})
 for n,ids in br.items(): print(n,round(np.mean(bc[np.ix_(ids,ids)][np.triu_indices(len(ids),1)]),3))
 rows=[]
 for j in frac.index:
  a=f.index(j) if j in f else None
  rows.append([j,names[j],len(tx.gs[j]),len(tx.U[j]),'|'.join(tx.U[j]),frac[j],a!=None,np.where(order==a)[0][0]+1 if a!=None else np.nan,bmap.get(j,''),'Retained' if j in bmap else ('Small branch' if j in f else ('Sex linked' if j in tx.sex else 'Low coverage'))])
 out(pd.DataFrame(rows,columns='signature program size exclusive genes fraction clustered leaf branch decision'.split()),'tree')
 studies=[];pairs=[]
 for h in x.itertuples():
  for key,idx in br.items():studies.append([h.split,h.project,h.diagnosis,h.site,h.n,key,*branch_stats(rho[h.project],idx)])
 summary=[]
 for split,v in x.groupby('split'):
  Ds={dx:means([rho[k]for k in h.project]) for dx,h in v.groupby('diagnosis')}
  for i,j in zip(*np.triu_indices(len(f),1)):
   vals=[p[i,j] for p in Ds.values()]
   pairs.append([split,names[f[i]],names[f[j]],bmap.get(f[i],''),bmap.get(f[j],''),bc[i,j],*tests(vals)])
 S=out(pd.DataFrame(studies,columns='split project diagnosis site n branch pairs internal external delta'.split()),'coherence')
 dx=S.groupby(['split','diagnosis','branch'],as_index=False).agg(n=('n','sum'),sources=('project','size'),valid=('internal','count'),rho=('internal','mean'),delta=('delta','mean'))
 out(dx,'diagnoses')
 for (split,key),h in dx.groupby(['split','branch']):
  for metric in ['rho','delta']:
   summary.append([split,key,metric,*tests(h[metric])])
 z=pd.DataFrame(summary,columns='split branch metric diseases effect lo hi p'.split());z['q']=np.nan
 ok=z.split.ne('Learning')
 z.loc[ok,'q']=bh(z.loc[ok,'p'])
 z.loc[~ok,['lo','hi','p']]=np.nan
 out(z,'summary');print(z.round(4).to_string(index=False))
 pair=pd.DataFrame(pairs,columns='split left right left_branch right_branch stability diseases rho lo hi p'.split())
 ok=pair.split.ne('Learning');pair.loc[ok,'q']=bh(pair.loc[ok,'p']);pair.loc[~ok,['lo','hi','p']]=np.nan
 out(pair,'pairs')
 pd.to_pickle((f,br,rho,bc,L,M),Q/'tree.pkl')
if __name__=='__main__':run()
