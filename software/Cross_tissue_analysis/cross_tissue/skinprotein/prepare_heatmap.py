from pathlib import Path
import os,pandas as pd
os.chdir(Path(__file__).resolve().parent)
def tab(tag):return pd.read_table(tag+'.tsv')
m=tab('shared_tissue')
s=tab('rna_sources').drop_duplicates('block_id').reset_index(drop=True)
s['column']=s.organ+' '+(1+s.groupby('organ').cumcount()).astype(str)
s[['column','block_id']].merge(tab('rna_sources')[['project','block_id','contrast','group1','group0','unit','n1','n0','platform','assay']]).to_csv('panel_b_key.tsv',sep='\t',index=False)
z=tab('rna_by_block').pivot(index='gene',columns='block_id',values='effect').loc[m[m.both].gene,s.block_id]
z.to_csv('panel_b.tsv',sep='\t')
