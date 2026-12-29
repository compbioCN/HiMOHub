from shared import *
Q=read('author_qtl.tsv.gz')
C=read('author_coloc.tsv.gz')
assert Q.groupby('gene').ensembl.nunique().max()==C.groupby('gene').ensembl.nunique().max()==1
B=Q[Q.term=='base']
I=adjust(Q[Q.term!='base'].copy(),'p_model')
assert I.p_model.notna().all()
save(I.sort_values('q'),'interaction_rescored')
A=I.loc[(I.adjusted<.05)|(I.q<.05)].copy()
A['program']=A.gene.apply(lambda g:'|'.join(names[k] for k in sets if g in sets[k]))
save(A.sort_values('p_model'),'interaction_candidates')
assert ((C.strict_support==1)==((C.h4>=.8)&(C.gwas_p<5e-8)&(C.eqtl_adjusted<.05)&(C.qtl_lead==C.eqtl_summary_lead))).all()
K=C[C.h4>=.8].copy()
K['program']=K.gene.apply(lambda g:'|'.join(names[k] for k in sets if g in sets[k]))
save(K.sort_values('h4',ascending=False),'coloc_candidates')
U=pd.DataFrame(index=pd.Index(genes,name='gene'))
for f,t in [(B,'cis'),(I,'interaction'),(C,'coloc')]:
 U[t+'_tested']=f.groupby('gene').size().reindex(U.index,fill_value=0)
 if t=='coloc':
  U['max_H4']=f.groupby('gene').h4.max()
  U['strict']=f.groupby('gene').strict_support.max()
 else:
  U[t+'_author_q']=f.groupby('gene').adjusted.min()
U['interaction_global_q']=I.groupby('gene').q.min()
U['program']=U.index.map(lambda g:'|'.join(names[k] for k in sets if g in sets[k]))
L=read('atac_gene_ranks.tsv').set_index('sample')
M=read('atac_inputs.tsv').set_index('sample')
assert M.index.is_unique and L.index.equals(M.index)
Y=[]
for label in ['myeloid','Tcell','Bcell','fibroblast','endothelial','NK','plasma']:
 t=M[M.job=='scATAC_243917_'+label]
 x=L.loc[t.index,L.columns.intersection(genes)].copy();x.index=t.donor
 U['atac_'+label]=x.mean()
 if label=='myeloid':ref=x
 else:U['myeloid_minus_'+label]=(ref-x).mean()
save(U.reset_index(),'gene_bridge')
out=[]
for field,source in [('interaction_global_q','interaction'),('strict','coloc')]:
 d=U[U[source+'_tested']>0].copy()
 d['is_hit']=(d[field]<.05 if source=='interaction' else d[field]==1)
 d['bin']=pd.qcut(d[source+'_tested'],10,labels=False,duplicates='drop')
 strata=list(d.groupby('bin'))
 for id,gs in sets.items():
  u=d.loc[d.index.intersection(gs)]
  if len(u)<4:continue
  null=np.array([1.])
  for _,v in strata:
   n=len(v.index.intersection(gs))
   if n:null=np.convolve(null,st.hypergeom.pmf(np.arange(n+1),len(v),v.is_hit.sum(),n))
  assert np.isclose(null.sum(),1)
  n=u.is_hit.sum()
  out.append(dict(field=field,program=names[id],signature=id,universe=len(d),positives=d.is_hit.sum(),program_genes=len(gs),tested=len(u),observed=n,expected=np.arange(len(null))@null,p=min(1,null[n:].sum()),hits='|'.join(u[u.is_hit].index)))
F=adjust(pd.DataFrame(out))
save(F,'program_enrichment')
print('Rows',len(Q),len(C),len(I),'Genes',Q.gene.nunique(),C.gene.nunique())
print(A[A.q<.05][['gene','context','term','variant','q']].to_string(index=False))
print(F.nsmallest(4,'p')[['program','observed','tested','expected','p','q']].to_string(index=False))
