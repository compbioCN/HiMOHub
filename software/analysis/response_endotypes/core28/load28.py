from checkmeta import *
import hashlib
old=B/'cellular_landscape'
catalog=pd.read_table(old/'landscape/catalog.tsv').set_index('short')
sets=pd.read_table(old/'core27/public/Source27_bulk_genes.tsv')
common={k:sorted(set.intersection(*[set(v.split('|'))for v in s.genes])) for k,s in sets.groupby('panel')}
panels={'Shared':['S100A8','S100A9']}
for k,l in [('Epithelial','Epithelial stress'),('Myeloid','S100 response')]:
 panels[k]=[x for x in catalog.loc[l,'genes'].split('|') if x not in panels['Shared']]
full=sum(panels.values(),[])
assert len(full)==len(set(full))==58
def output(v,name):v.to_csv(O/f'Transfer28_{name}.tsv',sep='\t',index=False,float_format='%.10g')
infos={'171012':('PsO','Secukinumab','Week 12'),'137218':('PsO','Secukinumab','Day 84'),'304063':('SpA','Secukinumab','Week 12'),'57376':('PsO, RA, PsA','Infliximab','Week 2 or 10'),'331382':('PsO','GLPG3970','Week 6'),'178228':('PsO','Ixekizumab','Week 4'),'53552':('PsO','Brodalumab','Day 15'),'53431':('PsO','UVB','Post-UV'),'150797':('AD','UVB','Three sessions'),'47751':('PsO','Etanercept','Day 14')}
def unpack(k):
 f=files(k) if k!='304063' else [P/'GSE304063_series_matrix.txt.gz',P/'GSE304063_counts.gz']
 d=head(f[0]);idx=d['geo_accession'][-1]
 t=pd.Series(d['title'][-1],index=idx)
 tags=pd.DataFrame({j:[x.split(': ',1)[-1] for x in s]for j,s in enumerate(d['characteristics_ch1'])},index=idx)
 v=pd.DataFrame(index=idx);v['organ']='Skin';v['dx']=infos[k][0];v['key']=t
 if k=='171012':
  v['who']=tags[3];v['time']=tags[5].map({'Psoriasis_PreTreatment':0,'Psoriasis_SecukinumabTreatmentWeek12':1})
  v=v[(tags[2]=='bulk')&(tags[7]=='TRUE')]
 if k=='137218':
  v['who']=t.str.extract('patient([0-9]+)')[0];v['time']=tags[4].map({'0':0,'84':1})
  v=v[tags[3]=='LS']
 if k=='304063':
  v['organ']='Synovium';v['dx']=tags[4];v['who']=tags[1];v['time']=tags[3].map({'wk0':0,'wk12':1})
  v['key']=[x.split(':')[-1].strip() for x in d['description'][1]]
 if k=='57376':
  part=t.str.split('_',expand=True);v['who']=part[2];v['dx']=part[1].replace({'Ps':'PsO'});v['time']=part[4].map({'wk0':0,'wk2':1,'wk10':1})
  v['organ']=part[3].map({'skinL':'Skin','knee':'Synovium'})
 if k=='331382':
  v['key']=t.str.split(', ').str[-1];v['who']=tags[6];v['time']=tags[2].map({'Baseline':0,'Week 6':1});v=v[tags[3].str.startswith('GLPG')]
 if k=='178228':
  v['who']=tags[3];v['time']=t.str.split('_').str[0].map({'baseline':0,'week 4':1});v['pasi']=tags[2].astype(float)
 if k=='53552':
  v['who']=t.str.split('_').str[0];v['time']=t.str.split('_').str[-1].map({'pre-dose':0,'day15':1})
  keys=v.loc[tags[2].str.contains('brodalumab',case=False),'who']
  v=v[t.str.contains('_lesional_') & v.who.isin(keys)]
 if k=='53431':
  v['who']=t.str.split('patient').str[-1];v['time']=t.str.split('_').str[1].map({'preUV':0,'postUV':1})
 if k=='150797':
  v['who']=t.str.extract('Sample ([0-9]+)')[0];v['time']=t.str.split('-').str[1].str[0].map({'1':0,'3':1})
 if k=='47751':
  v['who']=t.str.split('_').str[0];v['time']=t.str.split('_').str[3].map({'day0':0,'day14':1})
  v=v[t.str.contains('_PP_')]
 v=v.dropna(subset=['organ','time','who']);v=v[v.groupby(['organ','who']).time.transform('nunique')==2]
 assert not v.empty and v.groupby('who').dx.nunique().max()==1
 if k!='57376':assert not v.duplicated(['who','time']).any()
 platform=d['platform_id'][0][0]
 if k in ('171012','331382','304063'):
  used=f[-1];x=pd.read_table(used,index_col=0)
  assert x.columns.is_unique and v.key.is_unique and not set(v.key)-set(x.columns) and (x>=0).all().all()
  x=x[v.key].set_axis(v.index,axis=1)
  if k=='304063':genes=entrez.reindex(x.index).to_numpy()
  else:genes=ens.reindex(x.index.str.split('.').str[0]).to_numpy()
  assert pd.Series(genes).notna().mean()>.35
  y=np.log2(1+x.groupby(genes).sum().div(x.sum())*1e6).T
  scale='log2 CPM'
 else:
  used=f[0]
  with gzip.open(used,'rt') as z:
   for l in z:
    if l.startswith('!series_matrix_table_begin'):break
   x=pd.read_table(z,comment='!',index_col=0,low_memory=False)
  x.index=x.index.astype(str)
  assert set(v.index).issubset(x.columns)
  x=x[v.index]
  scale='log2 intensity'
  if x.quantile(.99).median()>40:
   print('intensity log',k,x.min().min(),x.max().max(),flush=True)
   if x.min().min()<0: x=np.arcsinh(x)/np.log(2);scale="asinh intensity, base 2"
   else:x=np.log2(1+x)
  a=ann.loc[ann.platform.eq(platform)].set_index('feature').symbol
  assert a.index.is_unique
  y=x.groupby(a.reindex(x.index).to_numpy()).median().T
 y=y[y.columns.intersection(full)]
 assert v.index.equals(y.index)
 print(k,len(v),len(y.columns),y.stack().quantile([.05,.95]).round(2).values,v.dx.value_counts().to_dict(),flush=True)
 assert set(panels['Shared'])<=set(y.columns)
 return v,y,[platform,scale,used.name,hashlib.sha256(used.read_bytes()).hexdigest(),str(d['pubmed_id'][0][0]) if d['pubmed_id']else '']
if __name__=='__main__':
 ann=pd.read_table(B/'study_harmonization/bulk/array_map.tsv.gz',dtype=str)
 ann=ann[ann.symbol.isin(full)]
 ens=pd.read_table(B/'reference_atlas/core/ensembl.tsv').drop_duplicates('id',keep=False).set_index('id').gene
 entrez=pd.read_table(P/'human.gz',usecols=['GeneID','Symbol']).drop_duplicates('GeneID',keep=False).set_index('GeneID').Symbol
 roster=[];data={};oldset=set()
 for oldid in sets.study.unique():oldset.update(head(B/'regional_validation/follow/private/GSE130588.gz' if oldid=='GSE130588' else files(oldid[3:])[0])['geo_accession'][-1])
 assert len(oldset)>500
 usedset=set()
 for k,(dx,drug,vis) in infos.items():
  v,y,desc=unpack(k)
  assert not set(v.index)&(oldset|usedset)
  usedset.update(v.index)
  for organ,df in v.groupby('organ'):
   a=y.loc[df.index].groupby([df.who,df.time]).mean()
   b,t=[a.xs(j,level=1).sort_index()for j in (0,1)]
   assert b.index.equals(t.index)
   x=df.groupby('who').dx.first().reindex(b.index)
   data[k,organ]=b,t,x
   roster.append(['GSE'+k,organ,','.join(sorted(x.unique())),drug,vis if k!='57376' else ('Week 2' if organ=='Skin' else 'Week 10'),len(b),len(df),*desc,len(set(df.index)&oldset),'New GEO' if k=='304063' else 'Archive'])
  pd.to_pickle((v,y),P/f'links{k}.pkl')
 output(pd.DataFrame(roster,columns='study tissue diagnoses treatment visit pairs profiles platform scale file sha256 pmid common_gsm_with_previous_15 source'.split()),'roster')
 pd.to_pickle(data,P/'pairs.pkl')
