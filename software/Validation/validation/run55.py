"""Apply fixed disjoint half-panels and fixed eligibility to additional donor-linked sources."""
from select55 import *
from scipy import stats
from scipy.sparse import load_npz,csr_matrix
def matrix(s,x):
    panels=read(C/'contrast_genes.tsv').query('eligible').copy()
    assert len(panels)==54
    sets={};order=[]
    for r in panels.itertuples():
        arms=[r.kept_1.split('|'),r.kept_2.split('|')]
        assert not set(arms[0])&set(arms[1])
        order.append([sets.setdefault(tuple(g[j::2]),len(sets)) for g in arms for j in [0,1]])
    genes=sorted(set().union(*sets))
    ix=pd.Index(read(X/'cells/genes.tsv').gene).get_indexer(genes);assert min(ix)>=0
    meas=load_npz(X/'cells/measured.npz').tocsr()[:,ix]
    units=read(M/'units.tsv').reset_index().set_index('unit')['index']
    z=np.full((len(x),len(genes)),np.nan)
    k=s[s.uid.isin(x.uid)]
    for u,group in k.groupby('unit'):
        y=x[x.unit==u]
        valid=meas[units[u]].toarray().ravel().astype(bool)
        m=load_npz(N/'pseudobulk'/f'{u}.npz').tocsr()[group.unit_row.values]
        np.testing.assert_allclose(m.sum(1).A1,group.mapped)
        jj=pd.MultiIndex.from_frame(y[['uid','lineage']]).get_indexer(pd.MultiIndex.from_frame(group[['uid','lineage']]))
        filt=jj>=0
        a=csr_matrix((np.ones(filt.sum()),(jj[filt],np.flatnonzero(filt))),shape=(len(y),len(group)))
        assert np.all(a@group.n.values==y.n.values)
        counts=a@m
        np.testing.assert_allclose(counts.sum(1).A1,y.mapped)
        z[np.ix_(y.index,valid)]=np.log2(1+counts[:,ix[valid]].toarray()*1e6/y.mapped.values[:,None])
    A=np.zeros((len(genes),len(sets)))
    for gg,j in sets.items():A[[genes.index(g) for g in gg],j]=1
    V=np.isfinite(z)@A
    return panels.reset_index(drop=True),order,np.nan_to_num(z)@A/np.maximum(1,V),(z>0)@A/np.maximum(1,V),V>=.8*A.sum(0)
def weights():
    # Derived only from the original 31 development sources. No estimates from validation used.
    ref=read(D.parent/'reliability/covariance.tsv.gz')
    train=ref[ref.split=='Discovery']
    assert train.block.nunique()==31
    w=train.groupby(['first','second','l','m'])[['iL','bL','iM','bM']].mean().to_numpy().reshape(-1,3,2,2)
    m=np.sqrt(np.maximum(w,0).prod(axis=-2))
    y=np.divide(m.min(axis=-1,keepdims=True),m,out=np.zeros_like(m),where=m>0)
    return dict(zip(sorted(set(zip(train['first'],train['second']))),y))
def score(r,x,mat,weight):
    L=r.triad.split('|')
    t=x[(x.id==r.id)&(x.tissue==r.tissue)&(x.modality==r.modality)&x.lineage.isin(L)]
    ix=t.groupby('uid').size().loc[lambda x:x==3].index
    assert len(ix)==r.donors and t[t.uid.isin(ix)].n.sum()==r.profiles
    panels,order,Y,E,V=mat
    Z=[];ok=[]
    for name in L:
        a=t[t.lineage==name].reset_index().set_index('uid').loc[ix]
        assert a.donor.nunique()==len(ix)
        k=a['index'].values;X=cov(a)
        assert len(ix)-np.linalg.matrix_rank(X)>=3
        z=stats.rankdata(Y[k],axis=0);z-=X@(np.linalg.pinv(X)@z)
        v=np.linalg.norm(z,axis=0)
        Z.append(z/np.maximum(1e-8,v));ok.append((v>1e-6)&V[k].all(0)&(E[k].mean(0)>=.1))
    Z=np.stack(Z);ok=np.logical_and.reduce(ok)
    out=[]
    for j,ids in enumerate(order):
        p=panels.iloc[j]
        a=Z[:,:,ids[:2]];b=Z[:,:,ids[2:]]
        W=np.stack((a+b,a-b))
        v=np.linalg.norm(W,axis=2,keepdims=True)
        keep=ok[ids].all() and v.min()>1e-9
        row={k:getattr(r,k) for k in ['id','tissue','modality','triad','donors','profiles','canonical']}
        row.update(first=p['first'],second=p['second'],program_1=p.label_1,program_2=p.label_2,measured=bool(keep))
        if keep:
            W/=v
            d=np.stack([(W[:,i]*W[:,j,:,::-1]).sum(1).mean(1) for i,j in [(0,1),(0,2),(1,2)]])
            for ei,edge in enumerate(['ab','ac','bc']):
                for mi,metric in enumerate(['intensity','bias']):
                    row[edge+'_'+metric]=d[ei,mi]
                    if r.canonical:row[edge+'_'+metric+'_weight']=weight[p.label_1,p.label_2][ei,mi]
            row.update(intensity=d[:,0].mean(),bias=d[:,1].mean(),delta=(d[:,0]-d[:,1]).mean())
            if r.canonical:
                h=d*weight[p.label_1,p.label_2]
                row.update(matched_i=h[:,0].mean(),matched_b=h[:,1].mean(),matched_gap=(h[:,0]-h[:,1]).mean())
        out.append(row)
    return pd.DataFrame(out)
def summarize(z):
    out=[]
    for group,t in [('Canonical',z[z.canonical & z.primary]),('Linked article',z[z.canonical & z.primary & z.citation]),('All canonical partners',z[z.canonical]),('Additional lineages',z[~z.canonical])]:
        for pre,keys in [('Raw',['intensity','bias']),('Matched',['matched_i','matched_b'])]:
            if group=='Additional lineages' and pre=='Matched':continue
            d=t.groupby('project')[keys].mean().dropna()
            m=d.values[:,0]-d.values[:,1]
            exact=(np.abs(np.array(list(itertools.product([-1,1],repeat=len(d))))@m)>=abs(m.sum())-1e-12).mean()
            ci=stats.ttest_1samp(m,0).confidence_interval()
            out.append(dict(group=group,metric=pre,projects=len(d),donors=t.donors.sum() if t.project.is_unique else None,positive=sum(m>0),intensity=d.values[:,0].mean(),bias=d.values[:,1].mean(),delta=m.mean(),lo=ci.low,hi=ci.high,p_exact=exact))
    df=pd.DataFrame(out);save(df,'replication');print(df.round(4).to_string(index=False))
def main():
    p,x,s=linked();a=audit(p);d=candidates(x,a)
    exclusions={179:'CD3-negative enrichment',125:'Isolated monocytes',67:'Separately sorted fractions',30:'Repeated visits'}
    d=d[d.df>=3].copy()
    d['exclusion']=d.id.map(exclusions).fillna('')
    save(d.drop_duplicates('source'),'screen')
    d=d[d.exclusion.eq('')].copy()
    d['primary']=~d.duplicated('source')
    d=d[d.primary|d.canonical].copy()
    d['citation']=d.id.map(a.links).ne('')
    assert d[d.primary].source.is_unique and len(d[d.primary & d.canonical])==4
    # Replay a previously assessed triad as a positive implementation check, never pool it.
    old=read(R/'response_endotypes/modules28/public/Module28_roster.tsv').query("source=='GSE298578'").iloc[0]
    oid=p.index[p.project==old.project][0]
    q=x[x.id.isin([oid,*d.id])].reset_index(drop=True)
    mat=matrix(s,q); w=weights()
    from types import SimpleNamespace
    check=SimpleNamespace(id=oid,tissue=old.tissue,modality='cell',triad='T|MonoMac|'+old.partner,donors=old.n,profiles=old.profiles,canonical=True)
    prior=read(C/'contrast_sources.tsv').query("source=='GSE298578'")
    vals=score(check,q,mat,w).query('measured')
    test=vals.merge(prior,on=['first','second'],validate='1:1')
    assert len(test)==len(prior)==len(vals)
    for v in ['bias','intensity']:
        np.testing.assert_allclose(test[v+'_x'],test[v+'_y'],atol=1e-8)
    print('Replayed',len(vals),'archived pairs from GSE298578',flush=True)
    tb=pd.concat([score(r,q,mat,w) for r in d.itertuples()],ignore_index=True)
    u=d.merge(tb,on=['id','tissue','modality','triad','donors','profiles','canonical'],validate='1:m')
    save(u,'all_tests')
    summ=tb.groupby(['id','tissue','modality','triad','donors','profiles','canonical'],as_index=False).agg(pairs=('measured','sum'),**{k:(k,'mean') for k in ['bias','intensity','delta','matched_i','matched_b','matched_gap']})
    z=d.merge(summ,validate='1:1')
    save(z,'source_means')
    print(z[['id','tissue','triad','donors','pairs','primary','intensity','bias','delta','matched_gap']].round(3).to_string(index=False))
    summarize(z)
if __name__=='__main__':main()
