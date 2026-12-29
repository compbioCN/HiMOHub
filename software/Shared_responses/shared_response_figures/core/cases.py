"""Re-estimate the three-lineage contrasts within cases or study controls only.
The original lineage triads are fixed. Source means receive equal weight.
Both input matrices and donor codes remain in memory.
"""
import sys
sys.dont_write_bytecode=True
from inputs import np,pd,st,O,sc,save,roster,infer,bh
from contrast import dot,unit

def read_arms():
    rows=pd.read_table(O/'contrast_genes.tsv')
    parts={}; idx=[]
    for row in rows.loc[rows.eligible].itertuples():
        a,b=[text.split('|')for text in (row.kept_1,row.kept_2)]
        assert not set(a)&set(b)
        idx.append((row,[parts.setdefault(tuple(group[h::2]),len(parts))for group in [a,b]for h in [0,1]]))
    design=np.zeros((len(sc.genes),len(parts)))
    for gs,j in parts.items():
        design[[sc.genes.index(g) for g in gs],j]=1.
    n=np.isfinite(sc.Z)@design
    return idx,np.nan_to_num(sc.Z)@design/np.maximum(n,1),(sc.Z>0)@design/np.maximum(n,1),n>=.8*design.sum(0)

def run():
    idx,y,c,v=read_arms()
    out=[];audit=[]
    for u in roster.itertuples():
        triad,rows=sc.get(u)
        q=triad[0]
        assert all(g.donor.equals(q.donor) and g.reference_class.equals(q.reference_class) for g in triad)
        for status in ['all','case','control']:
            use=np.ones(len(q),bool) if status=='all' else (q.reference_class==status).to_numpy()
            n=use.sum();df=0;mi=0
            key=[u.block,u.source,u.tissue,u.partner,u.fold,status,n]
            if n>=8:
                mats=[sc.cov(g.loc[use]) for g in triad]
                df=min(n-np.linalg.matrix_rank(d) for d in mats)
                if df>=3:
                    z=[];eligible=[]
                    for inds,d in zip(rows,mats):
                        k=inds[use]
                        resid,ok=sc.resid(y[k],d)
                        z.append(resid)
                        eligible.append(ok&v[k].all(0)&(c[k].mean(0)>=.1))
                    z=np.array(z)
                    ok=np.stack(eligible).all(0)
                    for pair,j in idx:
                        if not ok[j].all():continue
                        a,b=z[:,:,j[:2]],z[:,:,j[2:]]
                        if min(np.linalg.norm(a+b,axis=1).min(),np.linalg.norm(a-b,axis=1).min())<1e-9:continue
                        bias=unit(a-b);level=unit(a+b)
                        r=dot(bias,bias);s=dot(level,level)
                        out.append([*key,df,pair.first,pair.second,pair.label_1,pair.label_2,*r,r.mean(),s.mean(),s.mean()-r.mean()])
                        mi+=1
            audit.append([*key,df if n>=8 else None,mi,'eligible' if mi else ('n<8' if n<8 else 'residual df<3' if df<3 else 'no measured pair')])
    cols='block source tissue partner split status donors min_df'.split()
    m=pd.DataFrame(out,columns=cols+'first second label_1 label_2 T_M T_partner M_partner bias intensity delta'.split())
    assert not m.duplicated(['block','status','first','second']).any()
    # Test reconstruction against the existing mixed-source estimates before reporting restrictions.
    key=['block','first','second']
    mixed=m.query("status=='all'").set_index(key).sort_index()
    ref=pd.read_table(O/'contrast_sources.tsv').set_index(key).sort_index()
    assert mixed.index.equals(ref.index)
    np.testing.assert_allclose(mixed[['bias','intensity']],ref[['bias','intensity']],atol=1e-9,rtol=0)
    m=m[m.status!='all'].copy()
    save(pd.DataFrame(audit,columns=cols+['measurable_pairs','reason']),'cases_eligibility')
    save(m,'cases_contrasts')
    mean=m.groupby(cols,as_index=False).agg(pairs=('first','size'),intensity=('intensity','mean'),bias=('bias','mean'),delta=('delta','mean'))
    save(mean,'cases_sources')
    expected=(m.label_1=='IFN response')&(m.label_2=='Vascular response')
    focus=m[expected].copy()
    overall=[];pairs=[]
    for label,sel,term in [('All measured pairs',mean,'delta'),('IFN vs vascular',focus,'bias')]:
        for status in ['case','control']:
            raw=sel[sel.status==status]
            for split in ['Combined','Discovery','Held out']:
                a=raw if split=='Combined' else raw[raw.split==split]
                assert a.block.is_unique
                overall.append([label,status,split,term,a.donors.sum(),a.intensity.mean(),a.bias.mean(),(a[term]>0).sum(),*infer(a[term])])
    w=pd.DataFrame(overall,columns='test status split metric donors intensity bias positive sources estimate low high p'.split())
    w['q_four']=np.nan
    use=w.split=='Combined'
    w.loc[use,'q_four']=bh(w.loc[use,'p'])
    for (status,first,second,label1,label2),a in m.groupby(['status','first','second','label_1','label_2']):
        assert a.block.is_unique
        pairs.append([status,first,second,label1,label2,a.donors.sum(),(a.bias>0).sum(),*infer(a.bias)])
    h=pd.DataFrame(pairs,columns='status first second label_1 label_2 donors positive sources bias low high p'.split())
    def adj(z):
        assert len(z)<=55
        p=st.false_discovery_control(np.r_[z.fillna(1).to_numpy(),np.ones(55-len(z))])
        return np.where(z.notna(),p[:len(z)],np.nan)
    h['q_55']=h.groupby('status').p.transform(adj)
    w['q_bias55']=np.nan
    for r in h[(h.label_1=='IFN response')&(h.label_2=='Vascular response')].itertuples():
        w.loc[use&(w.test=='IFN vs vascular')&(w.status==r.status),'q_bias55']=r.q_55
    save(w,'cases_summary');save(h,'cases_bias')
    print(w.round(7).to_string(index=False))
if __name__=='__main__':run()
