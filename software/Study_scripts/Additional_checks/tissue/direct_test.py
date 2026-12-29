"""Reproduce and check direct program ranks from the two published TSVs.

Usage: python direct_test.py [--scores direct_scores.tsv] [--reference direct_lineage.tsv]
Optional --output writes the recomputed results to a separate path.

E, M and T denote epithelial cells, monocytes/macrophages and T cells. Within
each source pair we rank direct program scores over the same measured programs
in both sources. Each of the three organs contributes equally to the mean
within-organ correlation. Each of the three organ pairs contributes equally
to the mean across-organ correlation. Drop equals within minus across. For
the three contrasts in each panel we subtract the lineage drops and compute
their uncertainty jointly by deleting one source at a time within organ.
P values and 95% intervals use a normal approximation with jackknife SE.
Only the six between-lineage tests are adjusted together by Benjamini-Hochberg.
"""
import argparse
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata, norm, false_discovery_control

O=Path(__file__).resolve().parent
organs=['Gut','Lung','Skin']

def compare(frame,panel,deleted=None):
    table=frame.loc[frame.panel.eq(panel)]
    order=table[['source','tissue']].drop_duplicates().sort_values(['tissue','source'])
    assert not order.source.duplicated().any()
    tissues=dict(zip(order.source,order.tissue))
    assert set(tissues.values())==set(organs)
    groups={i:[x for x in tissues if tissues[x]==i]for i in organs}
    assert [len(groups[o]) for o in organs]==([10,8,8] if panel=='Matched' else [7,9,17])
    cols=['E','M','T']
    names=sorted(frame.program.unique())
    profiles={source:g.set_index('program').reindex(names)[cols].to_numpy().T for source,g in table.groupby('source')}
    pairs=[];counts=[]
    for first,second in combinations(tissues,2):
        x,y=profiles[first],profiles[second]
        ok=np.isfinite(x[0])&np.isfinite(y[0])
        counts.append(int(ok.sum()))
        xx=rankdata(x[:,ok],axis=1);yy=rankdata(y[:,ok],axis=1)
        xx-=xx.mean(axis=1,keepdims=True);yy-=yy.mean(axis=1,keepdims=True)
        rho=(xx*yy).sum(axis=1)/(np.linalg.norm(xx,axis=1)*np.linalg.norm(yy,axis=1))
        assert np.isfinite(rho).all()
        pairs.append((first,second,tuple(sorted([tissues[first],tissues[second]])),rho))
    def summary(exclude=None):
        by={}
        for s1,s2,key,x in pairs:
            if exclude in (s1,s2):continue
            by.setdefault(key,[]).append(x)
        assert len(by)==6
        within,between=[np.mean([np.mean(v,axis=0)for (o1,o2),v in by.items()if (o1==o2)==flag],axis=0)for flag in [True,False]]
        d=within-between
        contrasts=np.array([[1,0,0],[0,1,0],[0,0,1],[1,-1,0],[1,0,-1],[0,1,-1]])
        return np.stack([contrasts@u for u in (within,between,d)])
    within,between,d=summary()
    var=np.zeros_like(d)
    for members in groups.values():
        n=len(members)
        jk=np.stack([summary(s)[2]for s in members])
        if deleted is not None: deleted.append(jk.copy())
        var+=(n-1)/n*((jk-jk.mean(axis=0))**2).sum(axis=0)
    se=var**.5
    labels=['E','M','T','E-M','E-T','M-T']
    lo=d-norm.ppf(.975)*se;hi=d+norm.ppf(.975)*se
    return pd.DataFrame(dict(panel=panel,measure=labels,sources=len(profiles),pairs=len(pairs),
                             min_programs=min(counts),max_programs=max(counts),
                             within=within,across=between,drop=d,se=se,lo=lo,hi=hi,p=2*norm.sf(abs(d/se))))

def recompute(frame):
    assert len(frame)==4261 and frame.source.nunique()==59 and frame.program.nunique()==82
    assert not frame.duplicated(['panel','source','program']).any()
    assert np.isfinite(frame[['E','M','T']].to_numpy()).all()
    res=pd.concat([compare(frame,panel)for panel in ('Matched','Additional')],ignore_index=True)
    is_contrast=res.measure.str.contains('-')
    assert is_contrast.sum()==6
    res.loc[is_contrast,'q_contrast6']=false_discovery_control(res.loc[is_contrast,'p'])
    return res

def verify(res,reference):
    keys=['panel','measure']
    actual=res.set_index(keys).sort_index()
    expected=reference.set_index(keys).sort_index()
    pd.testing.assert_index_equal(actual.index,expected.index)
    for col in actual.columns:
        np.testing.assert_allclose(actual[col],expected[col],atol=0,rtol=1e-8,equal_nan=True,err_msg=col)

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--scores',type=Path,default=O/'direct_scores.tsv')
    parser.add_argument('--reference',type=Path,default=O/'direct_lineage.tsv')
    parser.add_argument('--output',type=Path)
    args=parser.parse_args()
    scores=pd.read_table(args.scores,float_precision='round_trip')
    reference=pd.read_table(args.reference,float_precision='round_trip')
    result=recompute(scores)
    verify(result,reference)
    if args.output:
        if args.output.resolve() in (args.scores.resolve(),args.reference.resolve()):
            parser.error('Choose an output file separate from the two inputs.')
        result.to_csv(args.output,sep='\t',index=False,float_format='%.12g')
    print('Verified all 12 estimates, standard errors, intervals and P values and all six adjusted contrasts.')
