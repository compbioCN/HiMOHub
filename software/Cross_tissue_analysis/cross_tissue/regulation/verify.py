from shared import *
import fitz
a=np.load(base/'reference_atlas/release/analysis_rows.npy',mmap_mode='r')
assert len(a)==23031807 and np.array_equal(a,np.load(base/'program_discovery/discovery/population/archive_row.npy',mmap_mode='r'))
assert (mod.genes==read(base/'program_families/atlas/families.tsv').set_index('family').genes.reindex(mod.index)).all()
pdf=fitz.open('Regulation.pdf')
fonts=[x[3].split('+')[-1] for x in pdf[0].get_fonts()]
assert 'ArialMT' in fonts and 'Arial-BoldMT' in fonts and all('Arial' in x for x in fonts)
spans=[s for b in pdf[0].get_text('dict')['blocks'] for l in b['lines'] for s in l['spans']]
assert all(x['size']>=8.99 and x['color']==0 for x in spans)
d=read('atac_inputs.tsv')
assert d['sample'].is_unique and d.project.nunique()==8 and len(d)==282
assert len(read('atac_condition.tsv'))==1176
assert len(read('interaction_rescored.tsv.gz'))==61115
h=read('lineage_balanced_depth.tsv')
assert len(h)==6 and (h.q<.05).all() and (h.estimate>0).all()
print('Passed. 23,031,807 atlas row IDs matched. All 85 frozen programs matched. ATAC designs, interaction models and six depth checks passed. Fonts',fonts)
