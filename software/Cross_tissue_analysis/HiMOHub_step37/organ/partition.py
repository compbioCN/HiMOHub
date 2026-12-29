"""A symmetric decomposition on the native score scale, including unmatched mass."""
import numpy as np,pandas as pd
from test_transfer import D,s,cl,p,data,tissue,groups,save
def components(group,panel,cutoff):
    ids=np.where(s.panel==panel)[0]
    w,c,n=[data[k][ids][:,cl.lineage==group,:] for k in ['W','C','N']]
    m=np.divide(c,w,out=np.zeros_like(w),where=w>0)
    good=w.sum(1)>.99
    o=tissue[ids]
    out=[]
    for a,b in [(0,1),(0,2),(1,2)]:
        left=np.where(o==a)[0];right=np.where(o==b)[0]
        i,j=[x.ravel() for x in np.meshgrid(left,right)]
        eligible=good[i]&good[j]
        measured=(n[i]>=cutoff)&(n[j]>=cutoff)
        gap=(c[i]-c[j]).sum(1)
        mixture=(measured*(w[i]-w[j])*(m[i]+m[j])*.5).sum(1)
        expression=(measured*(w[i]+w[j])*(m[i]-m[j])*.5).sum(1)
        unmatched=((~measured)*(c[i]-c[j])).sum(1)
        np.testing.assert_allclose(gap,mixture+expression+unmatched,atol=1e-12)
        # Per-program contrasts with at least five providing sources on each side.
        nf=good[left].sum(0);ng=good[right].sum(0)
        vals=np.stack([gap,mixture,expression,unmatched],axis=-1)
        def calc(drop):
            ok=eligible&((i!=drop)&(j!=drop))[:,None]
            return np.einsum('ikz,ik->kz',vals,ok)/np.maximum(1,ok.sum(0))[:,None]
        y=calc(-1)
        vv=np.zeros_like(y)
        for ix in [left,right]:
            vv+=(len(ix)-1)*np.var(np.stack([calc(k) for k in ix]),axis=0)
        for k in np.flatnonzero((nf>=5)&(ng>=5)):
            out.append([panel,group,cutoff,s.tissue[ids[left[0]]],s.tissue[ids[right[0]]],p.short[k],
                        nf[k],ng[k],*y[k],*np.sqrt(vv[k])])
    return out
if __name__=='__main__':
    vals=[r for cut in [1,10,30] for panel in ['Matched','Additional'] for g in ['Epithelial','MonoMac','T'] for r in components(g,panel,cut)]
    df=pd.DataFrame(vals,columns='panel lineage min_n left right program n_left n_right shift composition expression unsupported se_shift se_composition se_expression se_unsupported'.split())
    save(df,'partition_programs')
    # Signed projections on the vector of mean program shifts. Native-score weighting.
    keys=['panel','lineage','min_n','left','right']
    rows=[]
    for key,f in df.groupby(keys):
        y=f['shift'].to_numpy()
        parts=y@f[['composition','expression','unsupported']].to_numpy()/(y@y)
        np.testing.assert_allclose(parts.sum(),1)
        rows.append([*key,len(y),*parts])
    avg=pd.DataFrame(rows,columns=keys+['programs','composition','expression','unsupported'])
    save(avg,'partition_summary')
    print(avg.groupby(keys[:3])[['composition','expression','unsupported']].mean().round(3))
