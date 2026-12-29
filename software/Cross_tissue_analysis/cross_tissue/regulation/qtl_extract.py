from shared import *
i=read(gen/'source_index.tsv')
assert (i.status=='CRC_pass').all() and len(i)==795 and i.records.sum()==6578750
mp=read(base/'bulk_contrasts/genetic/mapping.tsv.gz').set_index('ensembl').gene
assert mp.index.is_unique
ts=[]
for g in read(gen/'qtl.tsv.gz',chunksize=100000,low_memory=False):
    g["gene"]=g.ensembl.map(mp)
    ts.append(g.loc[g.gene.isin(genes)&g.adjusted.notna()])
d=pd.concat(ts).merge(i[['archive','number','context','term','kind']],on=['archive','number','kind'],validate='m:1',how='left')
assert not d.term.isna().any()
save(d,'author_qtl')
ts=[]
for g in read(base/'bulk_contrasts/genetic/coloc.tsv.gz',chunksize=70000,low_memory=False):
    ts.append(g.loc[g.gene.isin(genes)])
save(pd.concat(ts),'author_coloc')
