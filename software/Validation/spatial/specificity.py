"""Separate transcript allocation from measured abundance and test dependence on reference genes."""
from analyze import *
from scipy.stats import ttest_ind
def incidence(c):
    p=c.set_index(groups+['field','gate']).sort_index()
    x,y=[p.xs(g,level='gate') for g in ['epithelial','immune']]
    assert x.index.equals(y.index)
    results=[]
    for target in ['IL32','Cytotoxic remainder','S100A8+A9','S100 remainder']:
        allgenes=ps if 'S100A8' in x.columns else cs
        if 'S100' in target and 'S100A8' not in x.columns:continue
        g={'IL32':['IL32'],'Cytotoxic remainder':[g for g in allgenes['Cytotoxic'] if g!='IL32'],'S100A8+A9':['S100A8','S100A9'],'S100 remainder':[g for g in allgenes['S100'] if g not in ['S100A8','S100A9']]}[target]
        a,b=x[g].sum(1),y[g].sum(1)
        for ref in ['profiles','depth']:
            u,v=x[ref],y[ref]
            ratio=(u+v).replace(0,np.nan)
            t=pd.DataFrame(dict(num=a*v/ratio,den=b*u/ratio,transcripts_E=a,transcripts_I=b,exposure_E=u,exposure_I=v)).groupby(groups).sum().reset_index()
            t['log2OR']=np.log2(t.num.where(t.num>0)/t.den.where(t.den>0))
            t['program']=ref
            t['gene']=target
            t['n_target']=t.transcripts_E+t.transcripts_I
            results.append(t)
    return pd.concat(results,ignore_index=True)
def ratios(c,v,k):
    s=pd.concat([incidence(d) for d in [c,v,k]],ignore_index=True)
    save(s,'abundance_specimens')
    t=unit_level(s)
    save(t,'abundance_units')
    z=overview(t)
    z['q']=z.groupby(['study']).p.transform(bh)
    z=z.rename(columns={'program':'exposure','gene':'target','OR':'rate_ratio','mean':'log2RR'})
    save(z,'abundance')
    rows=[]
    for (expo,name),r in t.groupby(genes):
        for a,b,key in [([cos_skin],[cos_uc],'CosMx'),(v_skin,[v_cd],'Visium')]:
            x,y=[r.loc[r.study.isin(k),'log2OR'].dropna().to_numpy() for k in [a,b]]
            est=ttest_ind(x,y,equal_var=False)
            ci=est.confidence_interval()
            p=np.mean(np.abs(contrasts(len(x),len(y))@np.r_[x,y])>=abs(x.mean()-y.mean())-1.e-10) if key=='CosMx' else est.pvalue
            rows.append(dict(platform=key,target=name,exposure=expo,n1=len(x),n2=len(y),skin=x.mean(),gut=y.mean(),delta=x.mean()-y.mean(),lo=ci.low,hi=ci.high,p=p))
    m=pd.DataFrame(rows)
    m['q']=m.groupby('platform').p.transform(bh)
    save(m,'abundance_comparison')
    print(z[z.target.eq('IL32')].round(4).to_string(index=False))
    print(m[m.target.str.contains('IL32|Cytotoxic')].round(4).to_string(index=False))
def robustness(c,v,k):
    # Remove one comparator at a time, keeping the IL32 numerator fixed.
    rows=[]
    for exon in ps['Cytotoxic']:
        if exon=='IL32':continue
        ss=mh(pd.concat([c,v],ignore_index=True),{'Cytotoxic':[g for g in ps['Cytotoxic'] if g!=exon]})
        tt=unit_level(ss.query('gene=="IL32"'))
        means=tt.groupby('study').log2OR.mean().to_dict()
        row={'omitted':exon,**means}
        row['vis_skin']=tt[tt.study.isin(v_skin)].log2OR.mean()
        rows.append(row)
    save(pd.DataFrame(rows),'IL32_comparator')
    # Check sites, marker gates, controls and the wider Crohn set separately.
    ref=read('visium_ref')
    cl=read('cd_metadata')
    u=read('visium')
    u=u[u.study.eq(v_cd)].copy()
    u['unit']=u.field.map(cl.set_index('field').specimen)
    narrow=read('cd_crosswalk').query('status=="retained"')
    subset=dict(CosMx_lesion=c[c.group.eq('LS')],CosMx_nonlesion=c[c.group.eq('NL')],Visium_reference=ref,
                CD_fistula=v[v.field.isin(narrow[narrow['fistula type'].ne('NONE')].field)],
                CD_ileum=v[v.field.isin(narrow[narrow['fistula type'].eq('NONE')].field)],
                CD_all_deposits_merge_TIP535=u,CD_exclude_site_conflicts=v[v.study.eq(v_cd)&~v.field.isin(['GSM8674633','GSM8674639','GSM8674640'])],
                kidney_control=k[k.group=='Cntrl'],kidney_SLE=k[k.group=='SLE'])
    rows=[]
    for name,df in subset.items():
        t=mh(df,{'Cytotoxic':(cs if name.startswith('kidney') else ps)['Cytotoxic']})
        for study,a in t[t.gene=='IL32'].groupby('study'):
            rows.append(dict(subset=name,study=study,**desc(a.log2OR)))
    save(pd.DataFrame(rows),'IL32_subsets')
    print(pd.DataFrame(rows).round(3).to_string(index=False))
    # Independent skin series are also shown separately. Confirming requires both directions.
    t=read('units')
    rows=[]
    for (pr,g),d in t.groupby(genes):
        row=dict(program=pr,gene=g)
        for st in v_skin:
            a,b=[d[d.study==i].log2OR.dropna().values for i in [st,v_cd]]
            row[st+'_n']=len(a)
            row[st+'_delta']=a.mean()-b.mean() if min(len(a),len(b))>=5 else np.nan
            row[st+'_p']=stats.ttest_ind(a,b,equal_var=False).pvalue if min(len(a),len(b))>=5 else np.nan
        rows.append(row)
    sep=pd.DataFrame(rows)
    panel=read('panel')
    j=sep.merge(panel[genes+['p','delta']],on=genes,how='left',validate='1:1')
    for a in v_skin:j[a+'_q']=j.groupby(j.gene.eq('S100A8+A9'))[a+'_p'].transform(bh)
    cols=[a+'_p' for a in v_skin]+['p']
    j['all_p']=np.where((j.delta*j[v_skin[0]+'_delta']>0)&(j.delta*j[v_skin[1]+'_delta']>0),j[cols].fillna(1).max(axis=1),1.)
    j['all_q']=j.groupby(j.gene.eq('S100A8+A9')).all_p.transform(bh)
    save(j,'separate_skin')
    print(j[j.gene=='IL32'].round(5).to_string(index=False))
if __name__=='__main__':
    c=read('cosmx')
    v=visium()
    k=read('xenium')
    ratios(c,v,k[k.group=='SLE'])
    robustness(c,v,k)
