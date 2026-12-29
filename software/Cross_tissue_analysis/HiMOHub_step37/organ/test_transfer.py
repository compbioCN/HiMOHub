"""Held-out reconstruction of tissue-specificity. Run using the public components."""
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import rankdata,norm,false_discovery_control
D=Path(__file__).resolve().parent
s,cl,p=[pd.read_table(D/(n+'.tsv')) for n in ['sources','clusters','programs']]
data=np.load(D/'components.npz')
tissue=pd.Categorical(s.tissue,categories=['Gut','Lung','Skin']).codes
groups=s.groupby(['panel','tissue']).indices
assert (s.groupby('panel').source.nunique()==[33,26]).all() and s.source.is_unique
master=[];perprogram=[];predictions=[];deletions=[];organpairs=[]
def save(x,title):x.to_csv(D/(title+'.tsv'),sep='\t',index=False,float_format='%.13g')
def grouped(x,t):return np.asarray([x[t==g].mean(0) for g in range(3)]).mean(0)
def pairs(x,t):
    return np.vstack([x[t==u].mean(0) for u in [0,4,8,1,2,5]])
def rho(x,ij,valid):
    def center(j):
        ranks=rankdata(np.where(valid[None,:,:],x[:,j],np.inf),axis=2)
        a=np.where(valid,ranks-(valid.sum(1)[:,None]+1)/2,0)
        return a/np.sqrt((a*a).sum(2,keepdims=True))
    return (center(ij[0])*center(ij[1])).sum(2).T
def calculate(group,mode,names=False):
    g=cl.lineage==group
    W,C,N=[data[k][:,g,:] for k in ['W','C','N']]
    if names:
        m=pd.get_dummies(cl.loc[g,'name']).to_numpy(float)
        W,C,N=[np.einsum('sqp,qt->stp',a,m) for a in [W,C,N]]
    valid=W.sum(1)>.99
    Y=C.sum(1)
    test=np.where(s.panel==('Matched' if mode=='reverse' else 'Additional'))[0]
    train=np.setdiff1d(np.arange(len(s)),test)
    active=(p.theme!='Epithelium').to_numpy() if mode=='no_epithelium' else np.ones(len(p),bool)
    i,j=np.triu_indices(len(test),1)
    mask=valid[test[i]]&valid[test[j]]&active
    assert mask.sum(1).min()>=18
    o=tissue[test]
    paircodes=np.minimum(o[i],o[j])*3+np.maximum(o[i],o[j])
    overlap=(np.minimum(W[test[i]],W[test[j]]).sum(1)*mask).sum(1)/mask.sum(1)
    def compute(exclude=-1,store=False,cached=None):
        if cached is None:
            a=train[train!=exclude]
            mean=Y[a].sum(0)/np.maximum(1,valid[a].sum(0))
            assert (valid[a].sum(0)>0).all()
            # Fixed centroids. Unsupported cluster-program combinations carry no shift.
            mass=W[a].sum(0)
            supported=(N[a]>=10).sum(0)>=2
            mu=np.divide(C[a].sum(0),mass,out=np.broadcast_to(mean,mass.shape).copy(),where=supported)
            observed=Y[test]
            estimate=np.einsum('ikp,kp->ip',W[test],mu)
            residual=observed-estimate+mean
            v=valid[test]&active
            errors=np.column_stack([(((observed-f)**2)*v).sum(1)/v.sum(1) for f in [mean,estimate]])
            coverage=((W[test]*supported).sum(1)*v).sum(1)/v.sum(1)
            x=np.stack([observed,estimate,residual])
            rr=rho(x,(i,j),mask)
            assert np.isfinite(rr).all()
            if store:
                for l,z in enumerate(test):
                    for b in np.flatnonzero(v[l]):
                        predictions.append([mode,group,s.source[z],s.tissue[z],p.short[b],observed[l,b],estimate[l,b],mean[b],residual[l,b],(W[z,:,b]*supported[:,b]).sum()])
                for b in np.where(active)[0]:
                    h=v[:,b]
                    if not all(sum(h&(o==a))>=3 for a in range(3)):continue
                    mse=grouped(np.column_stack([((observed[h,b]-f)**2) for f in [mean[b],estimate[h,b]]]),o[h])
                    perprogram.append([mode,group,p.short[b],p.theme[b],h.sum(),*mse,1-mse[1]/mse[0]])
            cached=(errors,coverage,rr)
        errors,coverage,rr=cached
        keep=test!=exclude
        k=keep[i]&keep[j]
        pp=pairs(np.column_stack([overlap,rr])[k],paircodes[k])
        if store:
            for name,obs in zip(['Gut / Gut','Lung / Lung','Skin / Skin','Gut / Lung','Gut / Skin','Lung / Skin'],pp):
                organpairs.append([mode,group,name,*obs])
        w=pp[:3].mean(0);b=pp[3:].mean(0)
        dif=w-b
        e0,e1=grouped(errors[keep],o[keep])
        values=dict(within_overlap=w[0],across_overlap=b[0],overlap_gap=dif[0],
                    observed=dif[1],mixture=dif[2],remaining=dif[3],attenuation=dif[1]-dif[3],
                    error_reduction=1-e1/e0,supported_mass=grouped(coverage[keep],o[keep]))
        return np.array(list(values.values())),cached,list(values)
    v,cache,cols=compute(store=True)
    vv=np.zeros_like(v)
    for ((panel,organ),members) in groups.items():
        r=[]
        for z in members:
            q=compute(z,cached=cache if z in test else None)[0]
            r.append(q)
            deletions.append([mode,group,s.source[z],*q])
        vv+=np.var(r,axis=0)*(len(r)-1)
    se=np.sqrt(vv)
    for j,name in enumerate(cols):
        a,h=v[j],se[j]
        pv=2*norm.sf(abs(a/h)) if name in ['overlap_gap','observed','remaining','attenuation','error_reduction'] else np.nan
        master.append([mode,group,name,len(train),len(test),mask.sum(1).min(),mask.sum(1).max(),a,h,a-1.959963985*h,a+1.959963985*h,pv])
    print(mode,group,dict(zip(cols,np.round(v,4))),flush=True)
    return cols
if __name__=='__main__':
    for mode in ['main','reverse','no_epithelium','merge_names']:
        for group in ['Epithelial','MonoMac','T']:
            cols=calculate(group,mode,mode=='merge_names')
    out=pd.DataFrame(master,columns='mode lineage statistic train test min_programs max_programs value se lo hi p'.split())
    use=out.p.notna()
    assert use.sum()==60
    out.loc[use,'q60']=false_discovery_control(out.loc[use,'p'])
    save(out,'transfer')
    save(pd.DataFrame(deletions,columns=['mode','lineage','omit']+cols),'transfer_deletions')
    save(pd.DataFrame(organpairs,columns='mode lineage organ_pair overlap observed mixture remaining'.split()),'transfer_pairs')
    save(pd.DataFrame(perprogram,columns='mode lineage program theme test_sources baseline_MSE mixture_MSE error_reduction'.split()),'transfer_programs')
    save(pd.DataFrame(predictions,columns='mode lineage source tissue program observed estimate baseline centered_residual supported_mass'.split()),'transfer_predictions')
