import pandas as pd,numpy as np,statsmodels.api as sm,sqlite3,hashlib,re
from pathlib import Path
from scipy import stats
D=Path(__file__).resolve().parent
R=D.parents[1]
M=R/'assay_comparisons/metabolite'
P=D.parent/'protein'
def save(d,n):d.to_csv(D/f'{n}.tsv',sep='\t',index=False,float_format='%.10g')
def bh(p):return stats.false_discovery_control(np.array(p))
files=pd.read_table(R/'assay_comparisons/protein/files.tsv')
db=sqlite3.connect('file:'+files[files.project.str.endswith('/IBDome')].iloc[0].path+'?mode=ro&immutable=1',uri=True)
reg=pd.read_table(M/'registry.tsv')
samples=pd.read_table(M/'samples.tsv.gz')
studies=pd.read_table(R/'source_registry/tables/studies.tsv',dtype=str)
assert len(reg)==20
audit=[]
for i in reg.itertuples():
 a=studies[studies.project==i.project].iloc[0]
 m=studies[~studies.project.isin(reg.project)]
 fields=['doi','pmid','bioproject']
 match=pd.concat([m[m[k]==a[k]] for k in fields if pd.notna(a[k])]+[m[m.title.str.lower()==a.title.lower()]])
 audit.append([i.project,a.modalities,a.doi,a.pmid,a.bioproject,samples.loc[samples.project==i.project,'source_subject_code_hash'].nunique(),len(match),i.url])
save(pd.DataFrame(audit,columns='source modality doi pmid bioproject donor_codes related_project_records url'.split()),'linkage')
assert [row[1]for row in db.execute('pragma table_info(data_stool)')]==['sample_id','stool_score']
print('cross-project exact links',sum(i[-2] for i in audit),flush=True)
program_genes=pd.read_table(P/'program_evidence.tsv').query('scope=="subjects"').set_index('program').program_genes
sets={
 'Tryptophan and kynurenine':('tryptophan kynurenine','IDO1 KYNU'),
 'Arginine cycle':('arginine ornithine citrulline','ARG1 ARG2 ASS1 ASL'),
 'Branched-chain amino acids':('leucine isoleucine valine','BCAT1 BCAT2'),
 'Aromatic amino acids':('phenylalanine tyrosine tryptophan','IL4I1 PAH'),
 'Purine catabolites':('inosine hypoxanthine xanthine','PNP XDH'),
 'Sulfur amino acids':('methionine cysteine cystine','CBS CTH')}
save(pd.DataFrame([(k,*v)for k,v in sets.items()],columns=['group','metabolites','transcripts']),'groups')
genes=' '.join(y for x,y in sets.values()).split()
t,_,_,_,_=pd.read_pickle(R/'response_endotypes/core28/private/bridge.pkl')
_,raw=pd.read_pickle(R/'cellular_landscape/phenotype/private/IBD.pkl')
t=t[t.loc[:,'4E-BP1':'uPA'].notna().any(axis=1)].copy()
t=t[t.groupby('pid').visit.transform('min')==t.visit]
x=raw.loc[t.index].groupby(t.pid).mean()
a=dict(db.execute('select ensg,hgnc_symbol from genes where hgnc_symbol in ('+','.join('?'*len(genes))+')',genes))
assert len(set(a.values()))==len(a)==len(genes)
sql='select gene_id,tpm from data_rnaseq where sample_id=? and gene_id in ('+','.join('?'*len(a))+')'
y=pd.DataFrame([{a[k]:np.log2(1+v)for k,v in db.execute(sql,[s,*a])} for s in t.sample_id],index=t.index)
assert np.allclose(raw.loc[t.index,'IDO1'],y.IDO1)
y=y.groupby(t.pid).mean()
c=t.groupby('pid').agg({**{k:'mean' for k in ['injury','ileal']},**{k:'first'for k in ['uc','age','female','Berlin']}})
pp=pd.read_table(P/'paired.tsv').query('test=="Same target"').feature.unique()
for name,lab in [('Interferon response','IFN'),('S100 inflammatory response','S100')]:
 g=sorted((set(program_genes[name].split('|'))&set(x))-set(genes)-set(pp))
 c[lab]=x[g].apply(lambda v:(v-v.mean())/v.std()).mean(axis=1)
 print(lab,len(g))
assert len(c)==156 and y.notna().all().all() and c.notna().all().all()
z=c.join(y).rank()
z=(z-z.mean())/z.std()
rows=[]
differences=[]
for group,(_,seq) in sets.items():
 for gene in seq.split():
  fit=sm.OLS(z[gene],sm.add_constant(z[c.columns])).fit(cov_type='HC3',use_t=True)
  d=fit.t_test("IFN = S100")
  differences.append([group,gene,len(c),d.effect.item(),*d.conf_int()[0],d.pvalue.item()])
  for score in ['IFN','S100']:
   rows.append([group,gene,score,len(c),int((y[gene]>0).sum()),fit.params[score],*fit.conf_int().loc[score],fit.pvalues[score]])
gene=pd.DataFrame(rows,columns='group gene predictor n nonzero beta lo hi p'.split())
gene['q']=bh(gene.p)
save(gene,'tissue_associations')
print(gene.nsmallest(10,'q').to_string(index=False),flush=True)
diff=pd.DataFrame(differences,columns='group gene n IFN_minus_S100 lo hi p'.split())
diff['q']=bh(diff.p)
save(diff,'direct_contrasts')
print(diff.nsmallest(8,'q').to_string(index=False))
