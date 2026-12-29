from analyze import *
s=load('reversal').query('q_rev<.05')
pc=load('paired_check').merge(s[['left','right','program','blood_mean','tissue_mean']],on=['left','right','program'],validate='m:1')
# Confirm the selected direction in the two compartments, adjusting all eligible source–candidate pairs.
pc['same_order']=(pc.blood_diff*pc.blood_mean>0)&(pc.tissue_diff*pc.tissue_mean>0)
pc['p_rep']=np.where(pc.same_order,pc.p_rev/2,1.-np.minimum(np.where(pc.blood_diff*pc.blood_mean>0,1,pc.blood_p/2),np.where(pc.tissue_diff*pc.tissue_mean>0,1,pc.tissue_p/2)))
pc['q_rep']=bh(pc.p_rep)
pc['q_rep_two_sided']=bh(pc.p_rev)
save(pc,'replication')
print(pc.groupby('source').agg(n=('program','size'),same=('same_order','sum'),passed=('q_rep',lambda x:(x<.05).sum())))
print(pc.query("program=='IL1R2 response'").T)
t=load('gene_terms')
u=t[t.test=='All'].set_index(['source','area','donors']).drop(columns=['test','diff'])
terms=u.groupby(level='area').mean().T
terms['change']=terms.Tissue-terms.Blood
top=terms.change.abs().nlargest(3).index
print(terms.sort_values('change').round(4))
print('Top genes',list(top))
a=u.xs('Blood',level='area');b=u.xs('Tissue',level='area')
gene_test=stats.ttest_ind(b,a,equal_var=False,axis=0)
terms['p']=gene_test.pvalue;terms['q']=bh(terms.p)
terms['blood_sources_measured_nonzero']=(a!=0).sum()
terms['tissue_sources_measured_nonzero']=(b!=0).sum()
paired=load('paired_terms');paired=paired[paired.test=='All'].set_index('area')
terms['paired_change']=paired.loc['Change',terms.index]
save(terms.rename_axis('gene').reset_index(),'drivers')
full=[t[['test','source','area','donors','diff']]]
for name,gs in [('No IL1R2',['IL1R2']),('No C1Q',['C1QB','C1QC']),('No leading three',list(top)),('No blood and tissue leaders',list(set(terms.Tissue.abs().nlargest(3).index)|set(terms.Blood.abs().nlargest(3).index)))]+[('Remove '+k,[k]) for k in terms.index]:
    full.append(u.drop(columns=gs).sum(axis=1).rename('diff').reset_index().assign(test=name))
tmp=pd.concat(full,ignore_index=True).rename(columns={'test':'program'}).assign(left='MonoMac',right='DC')
v=test(tmp,'diff',4);save(v.rename(columns={'program':'test'}),'sensitivity')
print(v[~v.program.str.startswith(('Omit','Remove'))][['program','blood_mean','tissue_mean','blood_n','tissue_n','q_rev','q_change']].round(5).to_string(index=False))
# Does the contrast itself change with study case status, within the same sources?
z=load('source_scores').query("status!='Combined'")
w=z.pivot(index=['area','source','left','right','program'],columns='status',values='diff').dropna().reset_index()
w['diff']=w['case']-w.control
w['donors']=1
ix=test(w,'diff',4).drop(columns=['blood_donors','tissue_donors'])
save(ix,'status_interaction')
print(ix.query("left=='MonoMac' and right=='DC' and program=='IL1R2 response'")[['blood_mean','tissue_mean','change','lo','hi','p_change','q_change']])
