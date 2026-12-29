from pathlib import Path
import hashlib,os
import numpy as np,pandas as pd
from scipy.stats import false_discovery_control as bh,rankdata,norm,mannwhitneyu,spearmanr
from itertools import permutations
D=Path(__file__).resolve().parent;os.chdir(D)
def tab(x):return pd.read_table(x,low_memory=False)
def save(d,x):d.to_csv(x+'.tsv',index=False,sep='\t',float_format='%.10g')
assert hashlib.sha256(Path('supp2.zip').read_bytes()).hexdigest()=='9c364d52f7d1375ad3b267297eda0022068e6ea2854db7ee35d5f121b16c3f98'
skin=pd.read_excel('supp2.zip',sheet_name='S1',header=1)
skin.columns=['row','gene','isoform','id','p_UH','p_LH','p_LU','fc_UH','fc_LH','fc_LU']
assert len(skin)==899 and (skin.fc_LH>0).all()
for a in ['UH','LH','LU']:skin['q_'+a]=bh(skin['p_'+a])
sets=tab('../../clinical_and_agent_studies/biology29/public/Inflammation29_genes.tsv')
assert sets.gene.is_unique
save(skin.merge(sets,on='gene').rename(columns=lambda c:c.replace('p_','reported_').replace('q_','extra_BH_')),'skin_selected')
print(skin.merge(sets,on='gene')[['gene','fc_LH','q_LH','fc_LU','q_LU']].to_string(index=False))
sk=skin.groupby('gene').fc_LH.median().to_frame('ratio')
gs=tab('../gutprotein/genes.tsv').set_index('gene')
prot={'Skin':sk,'Gut':gs}
families=tab('../../response_endotypes/modules28/public/Module28_atlas.tsv')
a=[]
for item in families.itertuples():
 flag=sk.index.isin(item.genes.split('|'))
 if flag.sum()<4:continue
 u,p=mannwhitneyu(sk.ratio[flag],sk.ratio[~flag],alternative='two-sided',method='asymptotic')
 a.append([item.program_name,flag.sum(),sk.ratio[flag].median(),u/(flag.sum()*(~flag).sum()),p,'|'.join(sk.index[flag])])
a=pd.DataFrame(a,columns=['name','n','median','percentile','p','genes']);a['q']=bh(a.p);save(a,'skin_programs')
print('Program screen',len(a));print(a.sort_values('q').head(6).iloc[:,:5])
d=tab('rna_sources.tsv')[['contrast','project','block_id','organ','unit','group1','group0','n1','n0','assay']]
z=pd.concat([tab(x) for x in ['study_harmonization.tsv','assay_comparisons.tsv']])
z=z.dropna(subset=['symbol','p','effect']).merge(d,on='contrast',validate='many_to_one')
z['gene']=z.symbol.str.strip()
# Combine duplicate features by their median within a study; equal weight within overlap blocks.
z['rank']=z.groupby('contrast').effect.rank(pct=True)
z=z.groupby(['organ','block_id','contrast','gene'],as_index=False)[['effect','rank']].median()
save(z[z.gene.isin(sets.gene)].merge(sets,on='gene',suffixes=('_effect','_program')),'rna_studies')
br=z.groupby(['organ','block_id','gene'],as_index=False)[['effect','rank']].mean()
b=br.groupby(['organ','gene']).agg(blocks=('effect','size'),positive=('effect',lambda x:sum(x>0)),median_effect=('effect','median'),mean_rank=('rank','mean')).reset_index()
b['protein_ratio']=[prot[k].ratio.get(g,np.nan)for k,g in zip(b.organ,b.gene)]
b=b[b.protein_ratio.notna()]
w=b.merge(sets,on='gene');save(w,'rna_protein')
print(w.query("gene.str.startswith('S100')",engine='python').to_string(index=False))
rng=np.random.default_rng(3712)
out=[]
for org,group in b.groupby('organ'):
 for fam in ['IFN','S100','All']:
  q=group if fam=='All' else group[group.gene.isin(sets[sets.program==fam].gene)]
  q=q[q.blocks>=d[d.organ==org].block_id.nunique()/2]
  if len(q)<4:continue
  x=rankdata(q.mean_rank);x-=x.mean();x/=np.linalg.norm(x)
  y=rankdata(q.protein_ratio);y-=y.mean();y/=np.linalg.norm(y)
  obs=x@y
  if len(x)<9:
   perm=np.asarray(list(permutations(x)))@y;p=np.mean(np.abs(perm)>=abs(obs)-1e-10);method='exact'
  elif fam=='All':
   p=spearmanr(x,y).pvalue;method='asymptotic'
  else:
   hits=0
   for _ in range(20):
    sim=rng.permuted(np.tile(x,(10000,1)),axis=1)@y
    hits+=sum(np.abs(sim)>=abs(obs)-1e-10)
   p=(hits+1)/200001;method='200000 label permutations'
  out.append([org,fam,len(q),obs,p,method])
a=pd.DataFrame(out,columns=['organ','set','genes','rho','p','method']);a['q']=bh(a.p);save(a,'ranks');print(a)

# Preserve reported intestinal hits; no conversion of an unspecified -Log P column.
gu=tab('../gutprotein/all.tsv');gu=gu[(gu.coverage=='+')&gu.symbols.notna()].copy()
gu['gene']=gu.symbols.apply(lambda s:s.split(';')[0]if len(set(s.split(';')))==1 else np.nan)
gu=gu.dropna(subset=['gene'])
gu=gu[~gu.duplicated('gene',keep=False)].copy()
sk2=skin.loc[~skin.duplicated('gene',keep=False)]
dt=sk2[['gene','fc_LH','p_LH','q_LH']].merge(gu[['gene','ratio','author_hit']],on='gene')
dt=dt[np.isfinite(dt.ratio)&(dt.ratio>0)].copy()
dt.columns=['gene','skin_fc','p_skin','q_skin','gut_fc','gut_author_hit']
dt['gut_author_hit']=dt.gut_author_hit.eq('+')
assert dt.gene.is_unique
dt['stricter_BH']=(dt.q_skin<.05)&dt.gut_author_hit&((dt.skin_fc-1)*(dt.gut_fc-1)>0)
dt['program']=dt.gene.map(sets.set_index('gene').program)
for organ in ['Skin','Gut']:
 t=b.loc[b.organ==organ].set_index('gene')
 for col in ['positive','blocks','mean_rank','median_effect']:dt[organ+'_'+col]=dt.gene.map(t[col])
dt['complete_RNA']=(dt.Skin_blocks==10)&(dt.Gut_blocks==6)
dt['all_RNA']=dt.complete_RNA&(((dt.Skin_positive==10)&(dt.Gut_positive==6)&(dt.skin_fc>1))|((dt.Skin_positive==0)&(dt.Gut_positive==0)&(dt.skin_fc<1)))
save(dt,'shared_tissue')
# S2 is the author list across all three contrasts. Its membership alone is not specific to L/H.
s2=pd.read_excel('supp2.zip',sheet_name='S2',header=1)
dt['skin_in_S2']=dt.gene.isin(s2.iloc[:,1].dropna())
dt['skin_screen']=dt.skin_in_S2 & (dt.p_skin < .05) & ((dt.skin_fc>=1.5) | (dt.skin_fc<=1/1.5))
dt['both']=dt.skin_screen & dt.gut_author_hit & ((dt.skin_fc-1)*(dt.gut_fc-1)>0)
dt['stricter_BH'] &= dt.both
dt=dt.rename(columns={'p_skin':'skin_reported_T_LH','q_skin':'skin_extra_BH'})
assert dt.both.sum()==15 and dt.stricter_BH.sum()==11
dt['skin_id']=dt.gene.map(sk2.dropna(subset=['gene']).set_index('gene').id)
dt['skin_excel_row']=dt.gene.map(sk2.dropna(subset=['gene']).set_index('gene').row)
print('shared',len(dt),sum(dt.both),sum(dt.both&(dt.skin_fc>1)),sum(dt.complete_RNA),sum(dt.all_RNA),sum(dt.all_RNA&dt.both))
print(dt[dt.both].iloc[:,:7].to_string(index=False))
print('intersection',dt.loc[dt.all_RNA&dt.both,'gene'].tolist())
# RNA reproducibility across overlap blocks; conservative two-sided test.
from scipy.stats import binomtest
wide=br.pivot(index='gene',columns=['organ','block_id'],values='effect').reindex(dt.gene)
complete=wide.dropna()
complete=complete.loc[complete.ne(0).all(axis=1)]
print('Sign test eligibility',len(complete))
x=complete.gt(0).sum(axis=1)
test=pd.DataFrame({'positive_RNA':x,'sign_p':x.apply(lambda k:binomtest(k,n=16).pvalue)})
test['sign_q']=bh(test.sign_p)
out=dt.join(test,on='gene')
print(out.loc[out.all_RNA,['gene','skin_fc','gut_fc','positive_RNA','sign_p','sign_q','both']])
save(out,'shared_tissue')
save(br.loc[br.gene.isin(dt.gene)],'rna_by_block')
print('rank',spearmanr(np.log2(out.skin_fc),np.log2(out.gut_fc)))
print('blocks',br.groupby('organ').block_id.nunique())
