"""Recompute all associations from aggregated public spatial fields. No external file needed."""
from pathlib import Path
from functools import lru_cache
import numpy as np
import pandas as pd
from scipy import stats
from itertools import combinations
D=Path(__file__).resolve().parent
def read(name):
    return pd.read_table(D/(name+'.tsv'),dtype={'unit':str})
def save(df,name):
    df.to_csv(D/(name+'.tsv'),index=False,sep='\t',float_format='%.10g',na_rep='NA')
P=read('programs')
ps={m.label:m.cosmx.split('|') for m in P[P.eligible].itertuples()}
cs={m.label:m.xenium_cosmx.split('|') for m in P[P.eligible].dropna(subset=['xenium_cosmx']).itertuples() if len(m.xenium_cosmx.split('|'))>=5}
cos_skin='GSE314158';cos_uc='GSE283625';cos_mixed='GSE234713'
v_skin=['GSE206391','GSE202011'];v_cd='GSE283945';v_sg='CELLxGENE'
v_lung='GSE318039';v_duo='GSE252545'
renal='GSE294965'
genes=['program','gene']
groups=['study','unit','group']
def mh(counts,programs):
    assert counts[sorted(set(sum(programs.values(),[])))].notna().all().all()
    pair=counts.set_index(groups+['field','gate']).sort_index()
    x,y=[pair.xs(g,level='gate') for g in ['epithelial','immune']]
    assert x.index.equals(y.index)
    results=[]
    for p,g in programs.items():
        for target in (g+(['S100A8+A9'] if p=='S100' and 'S100A8' in g else [])):
            pick=[target] if target!='S100A8+A9' else ['S100A8','S100A9']
            comp=[i for i in g if i not in pick]
            a,c=x[pick].sum(1),y[pick].sum(1)
            b,d=x[comp].sum(1),y[comp].sum(1)
            total=(a+b+c+d).replace(0,np.nan)
            table=pd.DataFrame(dict(num=a*d/total,den=b*c/total,a=a,b=b,c=c,d=d)).groupby(groups).sum().reset_index()
            table['program']=p
            table['gene']=target
            table['n_target']=table.a+table.c
            table['log2OR']=np.log2(table.num.where(table.num>0)/table.den.where(table.den>0))
            results.append(table)
    return pd.concat(results,ignore_index=True)
def unit_level(s):
    t=s.groupby(genes+['study','unit'],as_index=False).agg(n_specimens=('log2OR','count'),target_count=('n_target','sum'),log2OR=('log2OR','mean'))
    t.loc[t.study.eq(cos_skin)&t.n_specimens.ne(2),'log2OR']=np.nan
    return t
def desc(values):
    v=values.dropna().to_numpy()
    n=len(v)
    m=np.mean(v) if n else np.nan
    width=stats.sem(v)*stats.t.ppf(.975,n-1) if n>1 else np.nan
    w=(v>0).sum()
    count=np.count_nonzero(v)
    p=stats.binomtest(w,count,.5).pvalue if count>=5 else np.nan
    return dict(n=n,positive=w,mean=m,lo=m-width,hi=m+width,OR=2.**m,p=p)
def overview(t):
    rows=[]
    for k,df in t.groupby(genes+['study']):
        rows.append(dict(zip(genes+['study'],k))|desc(df.log2OR))
    summ=pd.DataFrame(rows)
    summ['q']=summ.groupby(['study',summ.gene.eq('S100A8+A9')]).p.transform(bh)
    return summ
def bh(vals):
    return stats.false_discovery_control(vals.fillna(1).to_numpy()).astype(float)
@lru_cache(None)
def contrasts(n,m):
    idx=np.array(list(combinations(range(n+m),n)),dtype=int)
    a=np.full((len(idx),n+m),-1/m)
    a[np.arange(len(idx))[:,None],idx]=1/n
    return a
def between(t,extra):
    rows=[]
    for k,df in t.groupby(genes):
        rec=dict(zip(genes,k))
        for cohort,nm in [(cos_skin,'skin'),(cos_uc,'uc'),(cos_mixed,'mixed'),(v_cd,'cd'),(v_sg,'gland'),(v_lung,'lung'),(v_duo,'duo'),(v_skin[0],'skin1'),(v_skin[1],'skin2')]:
            v=df[df.study==cohort].log2OR.dropna().to_numpy()
            rec[nm+'_n']=len(v)
            rec[nm]=v.mean() if len(v) else np.nan
        x,y=[df[df.study==cohort].log2OR.dropna().to_numpy() for cohort in [cos_skin,cos_uc]]
        rec['delta']=rec['skin']-rec['uc']
        rec['ratio']=2.**rec['delta']
        rec['p']=np.nan;rec['lo']=rec['hi']=np.nan
        if min(len(x),len(y))>=5:
            diffs=contrasts(len(x),len(y))@np.r_[x,y]
            rec['p']=np.mean(np.abs(diffs)>=abs(rec['delta'])-1.e-10)
            ci=stats.ttest_ind(x,y,equal_var=False).confidence_interval()
            rec['lo'],rec['hi']=ci.low,ci.high
        for a,b,nm in [(v_skin,[v_cd],'rep'),(v_skin,[v_sg],'skin_gland')]:
            rec[nm+"_p"]=rec[nm+"_delta"]=np.nan
            A=df[df.study.isin(a)].log2OR.dropna().to_numpy()
            B=df[df.study.isin(b)].log2OR.dropna().to_numpy()
            if min(len(A),len(B))>=5:
                u=stats.ttest_ind(A,B,equal_var=False)
                ci=u.confidence_interval()
                rec[nm+'_delta']=A.mean()-B.mean()
                rec[nm+'_p']=u.pvalue
                rec[nm+'_lo']=ci.low
                rec[nm+'_hi']=ci.high
        rows.append(rec)
    r=pd.DataFrame(rows)
    for prem in ('','rep_','skin_gland_'):
        r[prem+'q']=r.groupby(r.gene.eq('S100A8+A9'))[prem+'p'].transform(bh)
    r['both_p']=np.where(r.delta*r.rep_delta>0,np.maximum(r.p,r.rep_p),1.)
    r['both_q']=r.groupby(r.gene.eq('S100A8+A9')).both_p.transform(bh)
    save(r,'panel'+extra)
    return r
def visium(name="visium"):
    v=read(name)
    verified=read("cd_crosswalk").query('status=="retained"').field
    return v.loc[(v.study!=v_cd)|v.field.isin(verified)]
if __name__=='__main__':
    c=read('cosmx')
    x=read('xenium');x=x[x.group=='SLE']
    v=visium()
    z=mh(c,ps)
    q=mh(v,ps)
    d=pd.concat([z,q],ignore_index=True)
    save(d,'specimens')
    t=unit_level(d)
    save(t,'units')
    s=overview(t)
    save(s,'study_summary')
    r=between(t,'')
    m=mh(pd.concat([c,x,v],ignore_index=True),cs)
    save(m,'xenium_bridge_specimens')
    st=overview(unit_level(m))
    save(st,'xenium_bridge')
    d10=d.copy()
    d10.loc[d10.n_target<10,'log2OR']=np.nan
    between(unit_level(d10),'_ten')
    between(unit_level(pd.concat([z,mh(visium('visium_strict'),ps)],ignore_index=True)),'_strict')
    print(r.groupby('program')[['p','q','rep_q','both_q']].agg(lambda z:(z<.05).sum()))
    print(r[r.both_q<.05][['program','gene','skin','uc','mixed','skin1','skin2','cd','gland','lung','duo','q','rep_q','both_q']].round(3).to_string(index=False))
