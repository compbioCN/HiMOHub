"""Disease activity and treatment associations for the fixed branch scores."""
from tree import *
import json
def rho(a,b,bx,seed):
    n=len(a);r,p=st.spearmanr(a,b)
    rng=np.random.default_rng(seed)
    x=rng.integers(n,size=(bx,n))
    def rr(u):
        h=st.rankdata(u[x],axis=1);h-=h.mean(1)[:,None];return h/np.where(h.std(1)[:,None]==0,np.nan,h.std(1)[:,None])
    vals=(rr(a)*rr(b)).mean(1);ci=np.nanquantile(vals,[.025,.975])
    return n,r,*ci,p
def get():
    x,s,g,m=pd.read_pickle(Q/'data.pkl')
    c=pd.read_pickle(R/'HiMOHub_step21/expression/private/clinical.pkl')
    df=pd.read_table(R/'HiMOHub_phase1/tables/geo_samples.tsv.gz',dtype=str,usecols=['sample_id','project','characteristics_json'],keep_default_na=False).rename(columns={'sample_id':'sample'})
    rows=[];keep={}
    projects={
        112366:[('ses_cd','Ileal SES-CD',1),('response','Response at week 8',1)],
        206285:[('healing','Healing at week 8',1)],
        92415:[('mayo','Mayo',1),('response','Response at week 6',1)],
        66407:[('inflamed','Inflamed biopsy',1)],
        76925:[('fev1','Low FEV1',-1)],
        121239:[('sledai','SLEDAI',1)],
        93272:[('cdai','CDAI',1)],
        233900:[('crp mg_l','CRP',1)],
        80060:[('acr response at day 15','ACR response at day 15',1)]}
    scores=pd.read_pickle(Q/'branch_scores.pkl')
    for k,obs in projects.items():
        project=f'GEO/GSE{k}'
        item=x[x.project==project].iloc[0];assert item.donors
        i=scores[project]
        if k in [112366,206285,92415,66407,76925]:
            d=c[(c.project==project)&(c.arm=='case')].set_index('subject')
            assert set(d.index)==set(i.index)
            d=d.reindex(i.index)
        else:
            t=df[(df.project==project)&df['sample'].isin(i.index)]
            d=pd.DataFrame([dict(q.split(': ',1)for q in json.loads(b)if ': 'in q)for b in t.characteristics_json],index=t['sample']).loc[i.index]
            if k==80060:d['active']=d.treatment.eq('Canakinumab').astype(int)
        for key,name,sgn in obs:
            is_post=key in ['response','healing','acr response at day 15']
            y=sgn*pd.to_numeric(d[key],errors='coerce')
            if is_post:y=y.where(d.active.eq(1))
            y=y.dropna()
            h=i.loc[y.index]
            assert np.isfinite(h).all().all()
            keep[project,key]=h.assign(endpoint=y)
            for j in h:
                rows.append([project,item.diagnosis,'Treatment'if is_post else 'Activity',name,j,*rho(h[j].values,y.values,2500,k)])
    pd.to_pickle(keep,Q/'endpoints.pkl')
    r=pd.DataFrame(rows,columns='project diagnosis kind endpoint branch n rho lo hi p'.split());r['q']=bh(r.p)
    out(r,'clinical')
    print(r.sort_values('p').head(15).round(4).to_string(index=False))
    print(r.pivot_table(index=['kind','diagnosis','endpoint','n'],columns='branch',values='rho').round(3).to_string())
    # Clinically different endpoints are not pooled for inferential comparisons.
    t=r.groupby(['kind','diagnosis','branch']).rho.mean().reset_index()
    out(t,'clinical_summary')
    import statsmodels.api as sm
    inter=[]
    for k,key in [(112366,'response'),(206285,'healing'),(92415,'response')]:
        project=f'GEO/GSE{k}';u=scores[project]
        d=c[(c.project==project)&(c.arm=='case')].set_index('subject').reindex(u.index)
        for label in u:
            v=d[[key,'active']].join(u[[label]]).dropna()
            A=v.active.to_numpy();S=v[label].to_numpy();y=v[key].to_numpy()
            fit=sm.GLM(y,np.c_[np.ones(len(v)),A,S,A*S],family=sm.families.Binomial()).fit(cov_type='HC0')
            assert fit.converged
            for nm,vec in [('placebo',[0,0,1,0]),('active',[0,0,1,1]),('interaction',[0,0,0,1])]:
                co=np.dot(vec,fit.params)
                se=np.sqrt(np.array(vec)@fit.cov_params()@np.array(vec))
                inter.append([project,key,label,nm,len(v),int(y.sum()),*np.exp([co,co-1.96*se,co+1.96*se]),st.norm.sf(abs(co)/se)*2])
    t=pd.DataFrame(inter,columns='project endpoint branch term n events odds_ratio lo hi p'.split())
    t['q']=t.groupby('term').p.transform(bh)
    out(t,'interactions')
    print(t[t.term=='interaction'].sort_values('p').head().to_string(index=False))
if __name__=='__main__':get()
