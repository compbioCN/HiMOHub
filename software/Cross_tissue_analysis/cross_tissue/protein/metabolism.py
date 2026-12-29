from analysis import *
M='assay_comparisons/metabolite/'
t=read(M+'features.tsv.gz')
u=read(M+'evidence.tsv.gz')
s=read(M+'modelsamples.tsv.gz')
m={'MTBLS10392':'GBS','MTBLS6039':'Prostatitis','ST000899':'IBD','ST001639':'COPD','ST001949':'RA'}
u['study']=u.project.str.split('/').str[-1]
u=u[u.study.isin(m)].copy()
u['family']=u.study.map(m)
u['condition']=np.where(u.family=='IBD',u.contrast.str[-2:],u.family)
u=u.merge(t[['feature_key','display_label','identification_level','hmdb','kegg','pubchem','duplicate_name_rows','equal_profile_rows']],on='feature_key',validate='many_to_one')
# Match exact labels only (retaining reported isomers), accept L unqualified on common amino acids.
acids='alanine arginine asparagine aspartate citrulline cysteine glutamate glutamine glycine histidine isoleucine kynurenine leucine lysine methionine ornithine phenylalanine proline serine threonine tryptophan tyrosine valine'.split()
u['gene']=u.display_label.str.strip().str.lower().replace({'l-'+a:a for a in acids})
u['include']=((u.identification_level.isna()|u.identification_level.isin(['level1','level2'])) & (u.duplicate_name_rows==1) & (u.equal_profile_rows==1) & (u.label_caution=='as_reported'))
d=u[u.include].copy()
group=d.groupby('gene')
bad=set()
for col in ('kegg','hmdb','pubchem'):
 bad.update(group[col].nunique().loc[lambda x:x>1].index)
d=d[~d.gene.isin(bad)]
print('Metabolites',len(d),d.groupby('study').gene.nunique())
x=extract(d)
print('Metabolites tested',len(x),'BH',sum(x.q<.05));print(x.head(8).to_string(index=False))
save(x.rename(columns={'gene':'matched_label'}),'metabolites')
save(d[d.gene.isin(x.gene)][['study','condition','family','tissue','contrast','feature_key','feature','gene','kegg','hmdb','pubchem','identification_level','n1','n0','effect','lo','hi','p','fdr','scale']].rename(columns={'gene':'matched_label'}),'metabolite_input')
# Kynurenine/tryptophan paired, strictly positive, same file and same sample.
r=[]
for contrast,v in d[d.gene.isin(['kynurenine','tryptophan'])].groupby('contrast'):
 if len(v)!=2 or v.gene.nunique()!=2 or v.file_id.nunique()!=1: continue
 z=v.set_index('gene')
 f=np.load(R/(M+'input/'+v.file_id.iloc[0][:16]+'.npz'))
 g=s[s.contrast==contrast]
 assert g.sample_key.is_unique
 mat=pd.DataFrame(f['values'],columns=f['sample_keys'],index=f['feature_keys'])
 y=mat.loc[z.loc[['kynurenine','tryptophan']].feature_key,g.sample_key].to_numpy()
 assert np.isfinite(y).all() and (y>0).all()
 a=np.log2(y[0])-np.log2(y[1])
 l,h=a[g.is_case==1],a[g.is_case==0]
 e=l.mean()-h.mean()
 test=stats.ttest_ind(l,h,equal_var=False)
 ci=test.confidence_interval()
 r.append([v.study.iloc[0],v.condition.iloc[0],v.tissue.iloc[0],contrast,len(l),len(h),e,ci.low,ci.high,test.pvalue,2**e,2**ci.low,2**ci.high])
r=pd.DataFrame(r,columns=['study','condition','tissue','contrast','n1','n0','log2_change','lo','hi','p','relative_ratio','ratio_lo','ratio_hi'])
r['q']=BH(r.p)
print(r.to_string(index=False))
save(r,'kynurenine')
