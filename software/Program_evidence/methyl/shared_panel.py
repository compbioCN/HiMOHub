from scores import *
from functools import reduce
keys=['GSE110607_GPL13534_CD19','GSE59250_GPL13534_CD19','GSE32146_GPL13534_UC','GSE42921_GPL13534_UC']
items=[load(g) for g in s.itertuples() if g.contrast in keys]
probes=sorted(reduce(set.intersection,[set(y.index)for _,_,y,_ in items]))
rows=[];single=[]
for i,z,Y,g in items:
 keep=z.pair.ne('14') & ~z['sample'].isin(['GSM1291186','GSM1291195'])
 g=g._replace(df='11' if g.project=='GSE110607' else str(int(g.df)-(~keep).sum()))
 X=design(z[keep],g)
 _,_,p,gv=project(Y.loc[probes,keep.values])
 a,b=[sorted(set(p.genes.iloc[j].split('|'))-{'ANKRD22'}) for j in [0,1]]
 assert not set(a)&set(b)
 values=gv[a].mean(axis=1)-gv[b].mean(axis=1)
 estimates=fit(X,values.values[:,None])
 loo=[]
 for gene in a+b:
  score=gv[[j for j in a if j!=gene]].mean(axis=1)-gv[[j for j in b if j!=gene]].mean(axis=1)
  effect=np.linalg.pinv(X)[1]@score
  loo.append(effect)
  single.append(dict(contrast=g.contrast,gene=gene,program=names[0 if gene in a else 1],gene_effect=float(np.linalg.pinv(X)[1]@gv[gene]),omitted_effect=effect))
 rows.append(dict(contrast=g.contrast,n_case=(z.arm[keep]=='1').sum(),n_ref=(z.arm[keep]=='0').sum(),n_shared_probes=len(probes),n_ifn=len(a),n_s100=len(b),effect=estimates[0][0],ci_low=estimates[2][0],ci_high=estimates[3][0],p=estimates[4][0],loo_min=min(loo),loo_max=max(loo)))
result=pd.DataFrame(rows)
write(result,'shared_panel');write(pd.DataFrame(single),'shared_genes')
print(result.to_string(index=False))
