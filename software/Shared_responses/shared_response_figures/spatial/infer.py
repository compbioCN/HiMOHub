"""Separate BH families by question and model. Joint directional consistency by Bonferroni partial conjunction."""
from analyze import export,D,P,np,pd,stats
def bh(x):
    return stats.false_discovery_control(x.fillna(1.))
def summarize(df,cols,val='gap',min_n=4):
    x=df.groupby(cols+['model','kind','a','b'])[val].agg(n='count',mean='mean',sd='std').reset_index()
    x['se']=x.sd/np.sqrt(x.n)
    t=stats.t.ppf(.975,x.n-1)
    x['lo']=x['mean']-t*x.se
    x['hi']=x['mean']+t*x.se
    x['p']=np.where((x.n>=min_n)&(x.se>0),2*stats.t.sf(np.abs(x['mean']/x.se),x.n-1),np.nan)
    x['q']=x.groupby(['model','kind']).p.transform(bh)
    return x
def common(out):
    z=out.copy()
    z['plus']=np.where(z['mean']>0,z.p/2,1-z.p/2)
    z['minus']=1-z.plus
    for col in ['plus','minus']:z[col]=z[col].fillna(1)
    scope=['model','kind','a','b']
    data=[]
    for k,x in z.groupby(scope):
        assert len(x)==5
        p1,p2=sorted(x.plus),sorted(x.minus)
        test=[]
        for r in (2,3,4,5):
            pos,neg=p1[r-1],p2[r-1]
            test.extend([min(1.,2*(6-r)*min(pos,neg)),1 if pos<neg else -1])
        data.append([*k,x.p.count(),x['mean'].mean(),x['mean'].gt(0).sum(),*test])
    tests=pd.DataFrame(data,columns=scope+['tissues','average','n_positive']+sum([[f'p{r}',f'dir{r}']for r in (2,3,4,5)],[]))
    for r in (2,3,4,5):tests[f'q{r}']=tests.groupby(['model','kind'])[f'p{r}'].transform(bh)
    return tests
def infer():
    u=pd.read_table(P/'units.tsv')
    main=u[u.group.isin(['lesion','disease'])]
    external=u.query("group=='external'")
    sites=summarize(main,['tissue']);export(sites,'Tissue')
    sources=summarize(main,['study','src']);export(sources,'Source')
    rep=common(sites);export(rep,'Replication')
    ext=summarize(external,['study','tissue','unit_type'])
    keys=['model','kind','a','b']
    ext=ext.merge(rep[keys+['q2','dir2']],on=keys)
    ext['same_sign']=np.sign(ext['mean'])==ext.dir2
    ext['p_followup']=np.where(ext.same_sign,ext.p/2,1-ext.p/2)
    ext['q_followup']=ext[ext.q2<.05].groupby(['model','kind','study']).p_followup.transform(bh)
    export(ext,'External')
    # Within-person skin contrast. Equal weight per donor.
    pairs=u.query("tissue=='Skin' and group in ['lesion','reference']").set_index(['study','unit','group']+keys).gap.unstack('group')
    pairs['change']=pairs.lesion-pairs.reference
    pairs=pairs.reset_index()
    assert pairs.unit.nunique()==21
    skin=summarize(pairs,[],'change')
    by_study=summarize(pairs,['study'],'change')
    export(skin,'Skin');export(by_study,'Skin_sources')
    for grp in ['Within','Between','Marker']:
        a=rep[(rep.kind==grp)&(rep.model=='Adjusted')]
        print(grp,'Recurrent in 2 3 4 5',[(r,(a[f'q{r}']<.05).sum())for r in (2,3,4,5)])
        print(a.nsmallest(9,'p2')[['a','b','n_positive','p2','q2','q3','average']].to_string(index=False))
        ext2=ext[(ext.kind==grp)&(ext.model=='Adjusted')&(ext.q_followup<.05)]
        print('external',ext2.groupby('tissue').size().to_dict());print(ext2[['tissue','a','b','mean','q_followup']].head(9).to_string(index=False))
        skin2=skin[(skin.kind==grp)&(skin.model=='Adjusted')];print('Skin',sum(skin2.q<.05));print(skin2.nsmallest(3,'p')[['a','b','mean','q','n']].to_string(index=False))
if __name__=='__main__':infer()
