"""Recover compartment-, source- and donor-balanced scores. Write aggregates only."""
from pathlib import Path
from itertools import combinations
import numpy as np,pandas as pd
from scipy.stats import rankdata
D=Path(__file__).resolve().parent;R=D.parents[1]
def save(df,name):
    df.to_csv(D/(name+'.tsv'),sep='\t',index=False,float_format='%.12g')
m,X=pd.read_pickle(R/'cellular_landscape/core27/private/scores.pkl')
U=pd.read_table(R/'cellular_landscape/design/public/clusters.tsv').set_index('cluster')
F=pd.read_table(R/'program_families/atlas/families.tsv')
C=pd.read_table(R/'cellular_landscape/landscape/catalog.tsv').set_index('signature').loc[F.family]
assert np.array_equal(C.genes,F.genes) and C.short.nunique()==len(F)==85
assert np.array_equal(np.load(R/'reference_atlas/release/analysis_rows.npy',mmap_mode='r'),np.load(R/'program_discovery/discovery/population/archive_row.npy',mmap_mode='r'))
assert m.groupby('cluster')['count'].sum().reindex(U.index).equals(U.profiles) and U.profiles.sum()==23031807
assert U.cell.sum()==18770949 and U.nucleus.sum()==4260858 and len(U)==258
assert m.index.equals(pd.RangeIndex(len(m)))
CS=['B','T','NK','MonoMac','DC','Plasma']
C['sex_associated']=F.sex_flag.values
save(C.reset_index()[['signature','name','short','theme','genes','sex_associated']],'programs')
# Preserve the number of measured profiles and their score averages for all 258 × 85 combinations by assay.
core=~F.sex_flag.to_numpy(); labels=C.short.values
m['area']=m.tissue27.replace(dict.fromkeys(['Intestine','Small bowel','Ileum','Colon','Rectum','Duodenum'],'Gut'))
m['type']=np.select([m.area=='Blood',m.area.isin(['CSF','No site','Joint fluid','Marrow','Peritoneum','Lymph node'])],['Blood','Other'],default='Tissue')
m['eligible_map']=m.role.eq('donor_count') & m.scale.eq('counts') & m.reference_class.isin(['control','case']) & m.type.ne('Other')
from scipy import sparse as sp
def mean_by_cluster(z,label):
    pos=U.index.get_indexer(z.cluster)
    A=sp.csr_matrix((np.ones(len(z)),(pos,np.arange(len(z)))),shape=(len(U),len(z)))
    Y=X[z.index]
    den=A@(np.isfinite(Y)*z['count'].to_numpy()[:,None])
    num=A@np.nan_to_num(Y)
    avg=np.divide(num,den,out=np.full_like(num,np.nan),where=den>0)
    return pd.DataFrame({**{k:np.repeat(U[k].values,85)for k in ['lineage','name']},'cluster':np.repeat(U.index.values,85),'program':np.tile(labels,len(U)),**{f'{label}_measured':den.astype(int).ravel(),f'{label}_mean':avg.ravel()}})
hits=[]
for assay in ['cell','nucleus']:
    z=m.loc[m.modality.eq(assay)]
    hits.append(mean_by_cluster(z,assay))
    for code in ['Blood','Tissue']:
        hits.append(mean_by_cluster(z.loc[z.eligible_map & z.type.eq(code)],assay+'_'+code.lower()))
coverage=pd.concat([hits[0]]+[y.iloc[:,4:] for y in hits[1:]],axis=1)
save(coverage,'cluster_coverage')
# Groups with matching donor rosters by disease, tissue, size, or a shared donor key get only one vote.
a=m.loc[m.eligible_map&m.modality.eq('cell')].copy()
a['source']=a.block
for group in [('sc_04206','sc_88ebe','sc_63459'),('sc_88667','sc_dc15d','sc_f077e'),('sc_ebfe4','sc_b6599')]:
    assert a.loc[a.block.str[:8].isin(group)].block.nunique()==len(group)
    a.loc[a.block.str[:8].isin(group),'source']='pooled_'+group[0]
assert a.groupby('donor').source.nunique().max()==1
train=set(pd.read_table(R/'program_families/atlas/membership.tsv').block)
sources=[];part=[];matrix=[];paired=[];strata=[];detail=[]
for ss,df in a.groupby('source'):
    md=df.type.nunique()==2
    area='Paired' if md else df.type.iloc[0]
    sub=df[df.type.eq('Tissue')]
    site='|'.join(sorted(sub.area.unique())) or 'Blood'
    sources.append([ss,area,site,'|'.join(sorted(df.project.unique())),'|'.join(sorted(df.block.unique())),df.donor.nunique(),df['count'].sum(),df.block.isin(train).any(),'|'.join(sorted(set(df.diagnosis_code)-{''}))])
    # Aggregate strata within donor and broad compartment, then compare lineages in exactly matched donors.
    Z=df[df.lineage.isin(CS)]
    if Z.empty:continue
    def aggregate(df,groups):
        ids=pd.Index(sorted(df.donor.unique()))
        c=U.index[U.lineage.isin(CS)]
        def sub(x):
            dc=ids.get_indexer(x.donor);cc=c.get_indexer(x.cluster)
            assert dc.min()>=0 and cc.min()>=0
            y=X[x.index];k=np.zeros((len(ids),len(c),85));b=np.zeros_like(k)
            np.add.at(k,(dc,cc),np.nan_to_num(y));np.add.at(b,(dc,cc),np.isfinite(y)*x['count'].to_numpy()[:,None])
            out={}
            for lin in CS:
                jj=np.where(U.loc[c,'lineage'].to_numpy()==lin)[0]
                n=b[:,jj].sum(axis=1); scores=k[:,jj].sum(axis=1)/np.maximum(n,1)
                mask=(n>=10)&core[None,:]
                r=rankdata(np.where(mask,scores,np.nan),axis=1,nan_policy='omit')
                r=np.where(mask.sum(axis=1)[:,None]>=40,r/np.maximum(mask.sum(axis=1)[:,None],1),np.nan)
                out[lin]=(n,scores,r,b[:,jj],k[:,jj])
            return out
        return [sub(df.loc[df.type==g])for g in groups]
    def comp(d,lin,ok):
        n,s,r,b,k=d[lin]
        inv=(ok/np.maximum(n,1)/np.maximum(ok.sum(0),1))[:,None,:]
        w=(b*inv).sum(0);v=(k*inv).sum(0);counts=(b*ok[:,None,:]).sum(0)
        np.testing.assert_allclose(w.sum(0),ok.any(0),atol=1e-10)
        return w,v,counts
    groups=['Blood','Tissue'] if md else [area]
    for status,g in [('Combined',Z)]+([] if md else list(Z.groupby('reference_class'))):
        if len(g)==0 or g.type.nunique()<len(groups):continue
        panels=aggregate(g,groups)
        for left,right in combinations(CS,2):
            ok=np.logical_and.reduce([d[l][0]>=10 for d in panels for l in [left,right]])
            if ok.sum(0).max()<5:continue
            cols=np.flatnonzero(ok.sum(0)>=5)
            if md:
                if status!='Combined':continue
                from scipy.stats import ttest_1samp
                for j in cols:
                    vals=[(d[left][1]-d[right][1])[ok[:,j],j]for d in panels]
                    row=[ss,site,left,right,labels[j],len(vals[0])]
                    for v in [*vals,vals[1]-vals[0]]:
                        t=ttest_1samp(v,0);lo,hi=t.confidence_interval()
                        row.extend([v.mean(),lo,hi,t.pvalue if v.std()>0 else 1.])
                    paired.append(row)
                continue
            d=panels[0];a1,b1=d[left][1],d[right][1]; rr=d[left][2]-d[right][2]
            if status=='Combined':
                for l in [left,right]:
                    w,v,n=comp(d,l,ok)
                    cl=U.index[U.lineage.eq(l)]
                    for ci,ck in enumerate(cl):
                        good=cols[n[ci,cols]>0]
                        if good.size:
                            matrix.append(pd.DataFrame(dict(source=ss,left=left,right=right,program=labels[good],cluster=ck,profiles=n[ci,good].astype(int),weight=w[ci,good],value=v[ci,good])))
            for j in cols:
                i=ok[:,j]
                r=rr[i,j];rr0=r[np.isfinite(r)]
                part.append([ss,status,area,site,left,right,labels[j],sum(i),int(d[left][0][i,j].sum()),int(d[right][0][i,j].sum()),a1[i,j].mean(),b1[i,j].mean(),(a1[i,j]-b1[i,j]).mean(),rr0.mean() if len(rr0)>=5 else np.nan])
save(pd.DataFrame(sources,columns='source area site projects blocks donor_codes profiles in_discovery case_codes'.split()),'source_key')
save(pd.DataFrame(part,columns='source status area site left right program donors n_left n_right left_score right_score diff rank_diff'.split()),'source_scores')
save(pd.DataFrame(paired,columns='source site left right program pairs'.split()+[f'{k}_{s}'for k in ['blood','tissue','change']for s in ['diff','lo','hi','p']]),'paired_scores')
mat=pd.concat(matrix,ignore_index=True)
mat.to_csv(D/'components.tsv.gz',sep='\t',index=False,float_format='%.14g',compression=dict(method='gzip',compresslevel=2,mtime=0))
print(len(part),len(mat),len(paired))
