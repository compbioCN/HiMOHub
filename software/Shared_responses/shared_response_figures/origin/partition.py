"""Partition the shift in the lineage contrast across all source pairs without counting pairs as n."""
from analyze import *
ids=['left','right','program']
k=load('source_key').set_index('source')
z=load('reversal').query('eligible')
comp=pd.read_table(D/'components.tsv.gz')
parts=[];detail=[]
for key,m in comp.groupby(ids,sort=False):
    if key not in set(z[ids].itertuples(index=False,name=None)):continue
    s=m.source.drop_duplicates()
    sites=k.loc[s].area.values
    idx,c=pd.factorize(m.cluster);i=s.reset_index(drop=True)
    n=idx.size
    d=pd.Index(s).get_indexer(m.source)
    a=np.zeros((len(s),len(c),3))
    a[d,idx]=m[['weight','value','profiles']]
    left=c.str.startswith(key[0]+'.')
    sign=(left.astype(float)*2-1)
    x=a[sites=='Blood'];y=a[sites=='Tissue']
    assert min(len(x),len(y))>=8
    w,v,n=x[:,None,:].transpose(3,0,1,2);h,u,b=y[None,:,:].transpose(3,0,1,2)
    supported=(n>=10)&(b>=10)
    f=np.divide(v,w,out=np.zeros_like(v),where=w>0);g=np.divide(u,h,out=np.zeros_like(u),where=h>0)
    mix=(h-w)*(f+g)/2*supported
    expr=(g-f)*(w+h)/2*supported
    unresolved=(u-v)*(~supported)
    shift=(u-v)
    np.testing.assert_allclose(shift,mix+expr+unresolved,atol=1e-12)
    values=np.stack([shift,mix,expr,unresolved],axis=-1)*sign[None,None,:,None]
    pooled=values.sum(2)
    for j,term in enumerate(['Observed','Composition','Within','Unresolved']):
        yj=pooled[:,:,j]
        est=yj.mean()
        se=np.sqrt(yj.mean(0).var(ddof=1)/yj.shape[1]+yj.mean(1).var(ddof=1)/yj.shape[0])
        p=2*stats.norm.sf(abs(est/se)) if se>0 else 1
        parts.append([*key,term,len(x),len(y),est,se,est-1.96*se,est+1.96*se,p])
    v=values.mean((0,1))
    for j,cl in enumerate(c):
        detail.append([*key,cl,w[:,:,j].mean(),h[:,:,j].mean(),supported[:,:,j].mean(),*v[j]])
p=pd.DataFrame(parts,columns=ids+['term','blood_sources','tissue_sources','estimate','se','lower','upper','p'])
p['q']=p.groupby('term').p.transform(bh)
save(p,'decomposition')
c=pd.DataFrame(detail,columns=ids+['cluster','w_blood','w_tissue','supported','observed','composition','within','unresolved'])
save(c,'cluster_terms')
match=p.query('term=="Observed"').merge(z,on=ids)
np.testing.assert_allclose(match.estimate,match.change,atol=1e-10)
print(p.query('left=="MonoMac" and right=="DC" and program=="IL1R2 response"').to_string(index=False))
print(c.query('left=="MonoMac" and right=="DC" and program=="IL1R2 response"').sort_values('observed',ascending=False).head(8).to_string(index=False))
