"""Compare disjoint promoter-represented transcript sets in context-matched donor data."""
from score import *
from scipy.stats import ttest_ind
from itertools import combinations
c,m,u=metadata()
methyl=read(D.parent/'methyl/final_programs.tsv')
panels=['Interferon response','S100 inflammatory response']
cases={'SLE B cells':(['GSE59250','GSE110607'],'_CD19',[(17,'B','blood'),(54,'B','PBMC')]),
       'UC colonic tissue':(['GSE32146','GSE42921'],'_UC',[(12,'Total','mucosa of sigmoid colon'),(44,'Total','colon'),(52,'Total','colon'),(52,'Epithelial','colon')])}
rows=[]; syms=[]; loo=[]
for context,(gses,suffix,targets) in cases.items():
    sets=[]
    for p in panels:
        parts=[methyl.loc[(methyl.gse==g)&methyl.contrast.str.endswith(suffix)&(methyl.program==p),'genes'].item().split('|') for g in gses]
        only=set.intersection(*map(set,parts))-{'UTY','ANKRD22'}
        assert only<=set(read(D/'signatures.tsv').set_index('program').loc[p,'symbols'].split('|'))
        sets.append(only)
        syms.append(dict(context=context,program=p,studies='|'.join(gses),n=len(only),genes='|'.join(sorted(only))))
    assert not sets[0]&sets[1]
    for i,cl,tissue in targets:
        ctr=c[(c.id==i)&c.control_design&c.eligible_source&(c.tissue==tissue)&c.case.str.contains('sle|systemic lupus' if suffix=='_CD19' else 'ulcerative colitis',case=False)].iloc[0]
        r=m[(m.contrast==ctr.contrast)&(m.cluster==cl)].iloc[0]
        f,g=location(r)
        genes=read(g).gene.values
        d=read(f+'.design');a=d.iloc[:,1].values.astype(bool)
        e=read(f+'.donors',dtype={'donor':str});assert e.donor.nunique()==len(a) and r.n_case==a.sum() and r.n_ref==(1-a).sum()
        x=np.fromfile(f+'.bin',dtype='<i4').reshape(len(a),len(genes))
        scores=[];detected=[]; retained=[]
        for panel in sets:
            sel=np.isin(genes,list(panel));assert sel.sum()==len(panel),(r.key,panel-set(genes))
            vals=np.log2(1+x[:,sel].astype(float)*1e6/x.sum(1)[:,None])
            retained.append((genes[sel],vals));scores.append(vals.mean(1));detected.append(int((vals.sum(0)>0).sum()))
        y=scores[0]-scores[1]
        def delta(v):return v[a].mean()-v[~a].mean()
        for j,(names,vals) in enumerate(retained):
            for k,gene in enumerate(names):
                rest=(vals.sum(1)-vals[:,k])/(len(names)-1)
                diff=rest-scores[1] if j==0 else scores[0]-rest
                loo.append(dict(context=context,id=i,key=r.key,panel=panels[j],omitted_gene=gene,nonzero_donors=int((vals[:,k]>0).sum()),gene_delta=delta(vals[:,k]),gap_after_omission=delta(diff)))
        test=ttest_ind(y[a],y[~a],equal_var=False);lo,hi=test.confidence_interval()
        exact=np.nan
        if len(a)<20:
            draws=np.array([y[list(idx)].sum() for idx in combinations(range(len(a)),a.sum())])
            dif=draws/a.sum()-(y.sum()-draws)/(~a).sum()
            exact=(abs(dif)>=abs(delta(y))-1e-12).mean()
        X=d.to_numpy(dtype=float);assert np.linalg.matrix_rank(X)==X.shape[1]
        B=np.linalg.pinv(X);fit=B@y;res=y-X@fit
        se=np.linalg.norm(B[1]*res/(1-np.sum(X*B.T,axis=1)))
        dof=len(y)-X.shape[1]
        k=t.ppf(.975,dof)
        rows.append(dict(context=context,methylation='|'.join(gses),id=i,project=ctr.project,key=r.key,tissue=tissue,cluster=cl,case=ctr.case,reference=ctr.reference,n_case=r.n_case,n_ref=r.n_ref,genes_IFN=len(sets[0]),genes_S100=len(sets[1]),nonzero_IFN=detected[0],nonzero_S100=detected[1],delta_IFN=delta(scores[0]),delta_S100=delta(scores[1]),delta=delta(y),lo=lo,hi=hi,p=test.pvalue,p_exact=exact,terms=','.join(d.columns),hc3_delta=fit[1],hc3_lo=fit[1]-k*se,hc3_hi=fit[1]+k*se,hc3_p=2*t.sf(abs(fit[1]/se),dof)))
save(pd.DataFrame(loo),'crosscheck_omissions.tsv')
df=pd.DataFrame(rows)
df['q']=bh(df.p);df['hc3_q']=bh(df.hc3_p)
save(df,'crosscheck.tsv'); save(pd.DataFrame(syms),'crosscheck_genes.tsv')
print(df[['id','cluster','n_case','n_ref','delta_IFN','delta_S100','delta','lo','hi','p','q','p_exact','hc3_delta','hc3_q']].to_string(index=False))
