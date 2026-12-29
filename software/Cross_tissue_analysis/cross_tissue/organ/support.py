"""On directly shared support, compare ranks at exactly the same mixture in each pair."""
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import norm,false_discovery_control
from test_transfer import D,s,cl,p,data,tissue,groups,pairs,rho,save
def pair_stats(group,panel,tol,threshold):
    ix=np.where(s.panel==panel)[0]
    g=cl.lineage==group
    W,C,N=[data[k][ix][:,g,:] for k in ['W','C','N']]
    Y=C.sum(1)
    mu=np.divide(C,W,out=np.zeros_like(C),where=W>0)
    i,j=np.triu_indices(len(ix),1)
    o=tissue[ix]
    key=np.minimum(o[i],o[j])*3+np.maximum(o[i],o[j])
    matched=np.where((N[i]>=threshold)&(N[j]>=threshold),np.minimum(W[i],W[j]),0)
    mass=matched.sum(1)
    valid=mass>=tol
    standardized=matched/np.maximum(mass[:,None,:],1e-20)
    y=np.stack([Y[i],Y[j]])
    z=np.stack([np.einsum('ikg,ikg->ig',mu[q],standardized) for q in [i,j]])
    r=rho(np.stack([np.vstack(y),np.vstack(z)]),(np.arange(len(i)),np.arange(len(i))+len(i)),valid)
    keep=(valid.sum(1)>=20)&np.isfinite(r).all(1)
    codes=[0,4,8,1,2,5]
    counts=[sum(keep&(key==k)) for k in codes]
    return np.column_stack((ix[i],ix[j],key,keep,r,valid.sum(1),mass.max(1))),counts
def summary(x,panel):
    def delta(drop):
        ok=(x[:,3]==1)&(x[:,0]!=drop)&(x[:,1]!=drop)
        z=pairs(x[ok,4:6],x[ok,2])
        return z[:3].mean(0)-z[3:].mean(0)
    u=delta(-1)
    vv=np.zeros_like(u)
    for (k,o),ids in groups.items():
        if k!=panel:continue
        r=np.array([delta(z) for z in ids])
        vv+=np.var(r,axis=0)*(len(ids)-1)
    return u,np.sqrt(vv)
def program_tests(g,panel,tol=.10,threshold=10):
    ix=np.where(s.panel==panel)[0]
    W,C,N=[data[k][ix][:,cl.lineage==g,:] for k in ['W','C','N']]
    mu=np.divide(C,W,out=np.zeros_like(C),where=W>0)
    labels=['Gut','Lung','Skin']
    for a,b in [(0,1),(0,2),(1,2)]:
        left=np.where(tissue[ix]==a)[0];right=np.where(tissue[ix]==b)[0]
        i,j=[x.ravel() for x in np.meshgrid(left,right)]
        matched=np.where((N[i]>=threshold)&(N[j]>=threshold),np.minimum(W[i],W[j]),0)
        mass=matched.sum(1)
        valid=mass>=tol
        standardized=matched/np.maximum(mass[:,None,:],1e-20)
        effect=np.einsum('ikg,ikg->ig',mu[i]-mu[j],standardized)
        obs=(C[i]-C[j]).sum(1)
        def compute(drop,e=effect):
            ok=valid&((i!=drop)&(j!=drop))[:,None]
            return (e*ok).sum(0)/np.maximum(1,ok.sum(0))
        y=compute(-1);raw=compute(-1,obs)
        vv=np.zeros_like(y)
        counts=[]
        for ids in [left,right]:
            r=np.array([compute(z) for z in ids])
            vv+=np.var(r,axis=0)*(len(r)-1)
            counts.append(np.stack([valid[(i==k)|(j==k)].any(0) for k in ids]).sum(0))
        n,m=counts
        se=np.sqrt(vv)
        for h in np.flatnonzero((n>=5)&(m>=5)&(se>0)):
            yield [panel,g,labels[a],labels[b],p.short[h],int(n[h]),int(m[h]),valid[:,h].sum(),raw[h],y[h],se[h],y[h]-1.96*se[h],y[h]+1.96*se[h],2*norm.sf(abs(y[h]/se[h]))]
if __name__=='__main__':
    rec=[];cov=[];pr=[]
    for panel in ['Matched','Additional']:
        for g in ['Epithelial','MonoMac','T']:
            pr.extend(program_tests(g,panel))
            for tol in [.05,.1,.2]:
                with np.errstate(invalid='ignore'):
                    x,c=pair_stats(g,panel,tol,10)
                eligible=all(t>=5 for t in c)
                cov.append([panel,g,tol,*c,eligible])
                if not eligible:continue
                vals,err=summary(x,panel)
                for name,y,se in zip(['observed','common'],vals,err):
                    rec.append([panel,g,tol,name,sum(c),y,se,y-1.96*se,y+1.96*se,2*norm.sf(abs(y/se))])
    t=pd.DataFrame(rec,columns='panel lineage min_mass measure pairs delta se lo hi p'.split())
    assert np.isfinite(t.p).all()
    t['q']=false_discovery_control(t.p)
    save(t,'support')
    save(pd.DataFrame(cov,columns='panel lineage min_mass GG LL SS GL GS LS all_pairs_at_least_five'.split()),'coverage')
    out=pd.DataFrame(pr,columns='panel lineage left right program sources_left sources_right pairs observed common se lo hi p'.split())
    out['q']=false_discovery_control(out.p)
    save(out,'support_programs')
    wk=out.pivot(index=['lineage','left','right','program'],columns='panel',values=['common','q']).dropna()
    same=wk.common.prod(1)>0
    hits=wk[same&(wk.q.max(1)<.05)]
    print(t.query('min_mass==.1').to_string(index=False))
    print(len(out),len(hits))
    print(hits.loc[('T',)].sort_values(('q','Additional')).head(10))
