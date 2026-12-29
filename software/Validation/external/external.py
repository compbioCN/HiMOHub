"""Locked validation external tests. No individual-level identifiers in result files."""
from pathlib import Path
import hashlib,sys,re,csv,gzip,sqlite3,json,zipfile,ast
from collections import defaultdict
import numpy as np, pandas as pd, scipy.stats as st,statsmodels.api as sm
D=Path(__file__).resolve().parent
R=D.parents[1]
raw=D/'raw'
pub=D/'public'
pub.mkdir(exist_ok=True)
def save(rows,key):
 d=pd.DataFrame(rows)
 d.to_csv(pub/(key+'.tsv'),sep='\t',index=False,float_format='%.12g')
 return d
def digest(f):
 h=hashlib.sha256()
 with open(f,'rb') as s:
  for c in iter(lambda:s.read(1048576),b''):h.update(c)
 return h.hexdigest()
IDs=[168735,68801,113341,148381,57387,120396,57731,249451,36059]
def metadata(i):
 fields=defaultdict(list); labels=defaultdict(set)
 with gzip.open(raw/f'GSE{i}.txt.gz','rt') as f:
  for row in csv.reader(f,delimiter='\t'):
   if not row:continue
   if row[0]=='!series_matrix_table_begin':break
   fields[row[0]].extend(row[1:])
  sam=fields['!Sample_geo_accession'];n=len(sam)
  d=pd.DataFrame({'sample':sam,'name':fields['!Sample_title']}).set_index('sample')
  for j,v in enumerate(fields['!Sample_characteristics_ch1']):
   key,_,val=v.partition(': ')
   if val and val!='--':labels[(j%n,key.lower())].add(val)
  for (j,key),val in labels.items():
   if len(val)==1:d.loc[sam[j],key]=next(iter(val))
 return d,fields,sum(len(val)>1 for val in labels.values())
M={i:metadata(i) for i in IDs}
pairs=[('PF004','PF068'),('PF004','PF001'),('PF001','PF009'),('PF075','PF009')]
names={'PF004':'IFN response','PF068':'Vascular response','PF001':'Early response','PF009':'Cytotoxicity','PF075':'OSM / HBEGF'}
mappings=json.loads((D/'frozen.json').read_text())
gid,ens,exon,aff,panels=[mappings[k] for k in ['gid','ens','exon','aff','panels']]
panels={k:panels[k] for k in names}
allgenes=set(sum(list(panels.values()),[]))
def expression(i):
 d=M[i][0]
 if i in [113341,148381,120396]:
  a=pd.read_table(raw/f'GSE{i}.counts.gz',index_col=0)
  assert set(a.columns)==set(d.index)
  a=np.log2(1+1e6*a/a.sum())
  a.index=a.index.astype(str).map(gid)
  return a[a.index.isin(allgenes)].groupby(level=0).mean().T.loc[d.index]
 rows=[]
 with gzip.open(raw/f'GSE{i}.txt.gz','rt') as f:
  for line in f:
   if line.startswith('!series_matrix_table_begin'):break
  assert next(f).strip().replace('"','').split('\t')[1:]==list(d.index)
  for l in f:
   k=l.partition('\t')[0].strip('"')
   g=gid.get(k.split('_')[0]) if i in [168735,57731] else {68801:aff,36059:aff,57387:exon,249451:ens}[i].get(k)
   if g in allgenes:rows.append([g]+l.rstrip().split('\t')[1:])
  assert l.startswith('!series_matrix_table_end') or not l.strip()
 t=pd.DataFrame(rows).set_index(0).astype(float).groupby(level=0).mean().T;t.index=d.index
 return t
def z(x):return (x-x.mean())/x.std(ddof=0)
coverage=[];coeff=[];tests=[];summ=[];signed=[]
def evaluate(i,phase,endpoint,d,y=None,pair=None,cov=None,challenge=False,desc=None):
 x=matrices[i].loc[d.index]
 progs={}
 for k,p in panels.items():
  genes=[g for g in p if g in x and np.isfinite(x[g]).all() and x[g].std()>0]
  eligible=len(genes)>=max(4,len(p)*2/3)
  coverage.append(dict(series='GSE'+str(i),endpoint=endpoint,program=names[k],measured=len(genes),total=len(p),eligible=eligible,genes='|'.join(genes)))
  if eligible:progs[k]=z(z(x[genes]).mean(axis=1))
 for a,b in pairs:
  if a not in progs or b not in progs:continue
  X=pd.DataFrame(dict(intensity=z(progs[a]+progs[b]),bias=z(progs[a]-progs[b])))
  label=dict(series='GSE'+str(i),phase=phase,endpoint=endpoint,first=names[a],second=names[b])
  if desc is not None:
   for nm,v in X.groupby(desc):
    summ.append(dict(**label,group=nm,samples=len(v),**v.mean().to_dict()))
   continue
  Y=y.copy();groups=pair
  if challenge:
   ref=d.ref
   X=X[~ref]-X[ref].set_axis(pair[ref]).loc[pair[~ref]].set_axis(X[~ref].index)
   Y=y[~ref];groups=pair[~ref]
  Y=z(Y.rank())
  if cov is not None:X=X.join(cov.astype(float))
  if groups is not None:
   if not challenge:
    X-=X.groupby(groups).transform('mean')
    Y-=Y.groupby(groups).transform('mean')
   else:X=sm.add_constant(X)
   w=1/groups.groupby(groups).transform('size')
   fit=sm.WLS(Y,X,weights=w).fit(cov_type='cluster',cov_kwds={'groups':groups},use_t=True)
  else:
   X=sm.add_constant(X)
   fit=sm.OLS(Y,X).fit(cov_type='HC3',use_t=True)
  assert np.linalg.matrix_rank(X.values)==X.shape[1] and np.isfinite(Y).all()
  label.update(n=len(Y) if groups is None else groups.nunique(),specimens=len(Y))
  for k in ['intensity','bias']:
   lo,hi=fit.conf_int().loc[k]
   coeff.append(dict(**label,metric=k,beta=fit.params[k],low=lo,high=hi,p=fit.pvalues[k]))
  diffs=[fit.t_test('intensity '+s+' bias = 0') for s in ['-','+']]
  p1=max(st.t.sf(float(t.tvalue.item()),t.df_denom) for t in diffs)
  p2=max(float(t.pvalue.item()) if t.effect.item()>0 else 1 for t in diffs)
  left,right=diffs[0].conf_int().flatten()
  signed.append(dict(**label,I_minus_B=diffs[0].effect.item(),low=left,high=right,p=diffs[0].pvalue.item()))
  tests.append(dict(**label,intensity=fit.params.intensity,bias=fit.params.bias,margin=fit.params.intensity-abs(fit.params.bias),p=p1,p_two=p2))
matrices={}
for i in IDs:
 matrices[i]=expression(i)
 print(i,matrices[i].shape)
d=M[168735][0].copy()
d['grade']=d['reaction grade'].map({'-':0,'1+':1,'2+':2,'3+':3})
d['ref']=d.compound.isin(['Petrolatum','None','Isopropanol'])
d=d.dropna(subset=['grade']).groupby('donor',group_keys=False).filter(lambda x:x.ref.sum()==1 and len(x)>=2)
assert d[d.ref].grade.eq(0).all() and d.donor.nunique()==45
save(pd.crosstab(d.compound,d.grade.rename('grade')).reset_index(),'skin_grades')
evaluate(168735,'primary','Skin reaction grade',d,d.grade,d.donor)
evaluate(168735,'secondary','Challenge grade given class',d,d.grade,d.donor,pd.DataFrame({'irritant':d.compound.isin(['SLS','Cantharidin','Nonanoic acid'])}),True)
a=M[68801][0].copy();a['lesion']=a.filter(like='skintype').iloc[:,0]
d=a.groupby('patient id',group_keys=False).filter(lambda x:sorted(x.lesion)==['L','NL'])
assert d.groupby('patient id')['microarray batch'].nunique().eq(1).all() and d['patient id'].nunique()==26
assert d.groupby('patient id')['disease status'].nunique().eq(1).all()
save(pd.crosstab([d['microarray batch'],d['disease status']],d.lesion).reset_index(),'scalp_batches')
evaluate(68801,'primary','Lesional vs nonlesional scalp',d,(d.lesion=='L').astype(int),d['patient id'])
d=a[a.lesion=='L'];assert d['patient id'].is_unique
evaluate(68801,'secondary','Extensive vs patchy alopecia',d,d['disease status'].isin(['AT','AU']).astype(int),cov=pd.get_dummies(d['microarray batch'],drop_first=True))
d=M[113341][0]
assert d.name.str.extract('(CB[0-9]+)')[0].nunique()==len(d)
evaluate(113341,'primary','Esophageal eosinophils per field',d,d.filter(like='eosinophils').iloc[:,0].astype(float))
d=M[148381][0];d=d[d['disease state'].isin(['conventional EoE','Control'])]
evaluate(148381,'primary','Active esophagitis vs control',d,(d['disease state']=='conventional EoE').astype(int))
d=M[57387][0].dropna(subset=['m3 cadi']);assert d.name.is_unique
evaluate(57387,'secondary','3-month kidney CADI',d,d['m3 cadi'].astype(float))
d=d.dropna(subset=['m12 cadi'])
evaluate(57387,'secondary','12-month CADI given baseline',d,d['m12 cadi'].astype(float),cov=z(d[['m3 cadi']].astype(float).rank()))
d=M[120396][0];assert d.name.is_unique
evaluate(120396,'secondary','Blood and concurrent ACR',d,(d['acr at 3m']=='Yes').astype(int))
d=M[57731][0];d=d[~d['renal biopsy group'].str.endswith('(IFTA)')];assert d.name.is_unique
evaluate(57731,'secondary','PBMC and one-year inflammatory lesions',d,(d['renal biopsy group']!='NORMAL').astype(int))
def adjust(rows,ks,key):
 t=pd.DataFrame(rows)
 for k in ks:t['q'+k[1:]]=t.groupby('phase')[k].transform(lambda x:st.false_discovery_control(x.to_numpy()))
 return save(t,key)
c=adjust(coeff,['p'],'coefficients');t=adjust(tests,['p','p_two'],'dominance')
adjust(signed,['p'],'signed_exploratory')
for src,term in [('BX','Kidney graft'),('PAX','Whole blood')]:
 d=M[249451][0];d=d[d.name.str.contains(src)]
 evaluate(249451,'descriptive',term,d,desc=d.tag)
d=M[36059][0];d=d[d.filter(like='histologic').iloc[:,0].isin(['Others','ABMR','TCMR','Mixed']) & (d.filter(regex='^diagnosis').iloc[:,0]!='Nephrectomy')]
evaluate(36059,'descriptive','Kidney histology',d,desc=d.filter(like='histologic').iloc[:,0])
save(summ,'descriptive');save(coverage,'coverage')
# Reviewer-requested sensitivity of the case-only scalp phenotype to demographic and site adjustment.
a=M[68801][0].copy()
d=a[a.filter(like='skintype').iloc[:,0]=='L']
for k in ['microarray batch','registry site','gender']:
 assert pd.crosstab(d[k],d['disease status'].isin(['AT','AU'])).min().min()>0
save(pd.crosstab(d['microarray batch'],d['disease status']).reset_index(),'scalp_extent')
cov=pd.get_dummies(d[['microarray batch','gender','registry site']],drop_first=True,dtype=float)
cov['age']=z(d.age.astype(float))
assert cov.shape[1]==11
coeff=[];signed=[];tests=[]
evaluate(68801,'exploratory','Extent given age, sex, site and batch',d,d['disease status'].isin(['AT','AU']).astype(int),cov=cov)
adjust(coeff,['p'],'scalp_sensitivity')
adjust(signed,['p'],'scalp_sensitivity_signed')
