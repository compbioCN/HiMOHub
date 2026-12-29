"""Exploratory subpanels chosen after the pair analysis. Never label a composite signal as its namesake gene class."""
from analyze import *
from infer import common,summarize
ecm=programs['Complement / ECM']
ig=programs['Immunoglobulin']
sub={'C1Q':('C1QA','C1QB','C1QC'),'Matrix':('LUM','COL3A1','SPARC','TIMP3')}
sub['Other']=tuple(k for k in ecm if k not in sub['Matrix']+sub['C1Q'])
sub['IGH']=tuple(k for k in ig if k.startswith('IGH') and k!='IGHGP')
sub['Non-Ig']=tuple(k for k in ig if not k.startswith('IG') and k!='JCHAIN')
sub['Composite']=ecm
assert set(sub['Matrix']+sub['C1Q']+sub['Other'])==set(ecm)
export(pd.DataFrame([[k,'|'.join(v)]for k,v in sub.items()],columns=['panel','genes']),'Components')
def measure(m,panels=('Matrix','C1Q','Other','Matrix minus C1Q','Composite'),assays=('Fibroblast','IGH','Non-Ig')):
    xy,dep,rich,z=get_x(m);n=len(dep)
    def score(v):
        hit=[k for k in v if k in z]
        if len(hit)>=.8*len(v):return z[hit].mean(1).values
        return np.full(n,np.nan)
    ctrl=np.column_stack([score(g) for g in markers.values()])
    raw=np.column_stack([score(g) for g in sub.values()])
    tech=np.c_[np.ones(n),np.log(dep),np.log(rich)]
    full=np.c_[tech,ctrl]
    adj=lambda a,b:a-b@np.linalg.pinv(b)@np.nan_to_num(a)
    M=adj(ctrl,tech)
    X=adj(raw,full)
    Y=np.c_[X,M]
    e=cKDTree(xy).query_pairs(4.001,output_type='ndarray')
    distance=np.linalg.norm(xy[e[:,0]]-xy[e[:,1]],axis=1)
    vals=[]
    for mask in [distance<=1.01,(distance>3.01)&(distance<=4.01)]:
        u,v=e[mask].T
        w=np.bincount(e[mask].ravel(),minlength=n)
        centered=Y-(w@Y)/w.sum()
        sd=np.sqrt(w@(centered**2)/w.sum())
        Z=centered/np.where(sd>1e-8,sd,np.nan)
        net=csr_matrix((np.ones(len(u)),(u,v)),shape=(n,n));net+=net.T
        out=Z.T@(net@Z)/w.sum()
        labels=list(sub)+list(markers)
        cross=pd.DataFrame(out,columns=labels,index=labels)
        data=[]
        for a in panels:
            for b in assays:
                z=cross.loc[a,b] if a!='Matrix minus C1Q' else cross.loc['Matrix',b]-cross.loc['C1Q',b]
                data.append([a,b,z])
        vals.append(data)
    frame=pd.DataFrame(vals[0],columns=['a','b','near']);frame['far']=[k[2] for k in vals[1]]
    frame['gap']=frame.near-frame.far
    frame['kind']='Component';frame['model']='Adjusted';frame['key']=m.key
    return frame
def test():
    aux=get_meta();aux=aux[aux.group.isin(['lesion','disease','reference','external'])]
    meta=aux.drop(columns='path')
    q=pd.concat([measure(m)for m in aux.itertuples()]).merge(meta,on='key')
    u=q.groupby(['study','src','tissue','unit_type','group','unit','a','b','kind','model'],as_index=False)[['near','far','gap']].mean()
    export(u,'components',True)
    m=u[u.group.isin(['lesion','disease'])]
    s=summarize(m,['tissue'])
    ext=summarize(u.query("group=='external'"),['tissue'])
    export(s,'Components_main');export(ext,'Components_external')
    r=common(s);export(r,'Components_recurrent')
    keys=['model','kind','a','b']
    pairs=u.query("tissue=='Skin' and group in ['lesion','reference']").set_index(['study','unit','group']+keys).gap.unstack('group')
    pairs['change']=pairs.lesion-pairs.reference
    skin=summarize(pairs.reset_index(),[],'change')
    export(skin,'Components_skin')
    for k,t in [('recurrence',r),('external',ext[ext.b.eq('Fibroblast')]),('skin',skin)]:
        print(k,t.round(5).to_string(index=False))
if __name__=='__main__':test()
