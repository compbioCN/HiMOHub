from pathlib import Path
import numpy as np,pandas as pd
import sys
D=Path(__file__).resolve().parent
R=Path(sys.argv[1]) if len(sys.argv)>1 else D.parents[1]
meta,expr=pd.read_pickle(R/'cellular_landscape/core27/private/scores.pkl')
assert meta['count'].sum()==23031807
assert np.array_equal(np.load(R/'reference_atlas/release/analysis_rows.npy',mmap_mode='r'),np.load(R/'program_discovery/discovery/population/archive_row.npy',mmap_mode='r'))
f=pd.read_table(R/'program_families/atlas/families.tsv')
valid=~f.sex_flag.to_numpy()
organs=['Gut','Skin','Lung']
groups=['Epithelial','MonoMac','T']
meta['o']=meta.tissue27.map(lambda y:'Gut' if y in ['Intestine','Small bowel','Ileum','Colon','Rectum','Duodenum']else y)
md=meta.query("scale=='counts' and modality=='cell' and lineage in @groups and o in @organs and role=='donor_count'").copy()
if __name__=='__main__':
 z=md.query("reference_class in ['case','control']").groupby(['o','block','reference_class','donor','lineage'])['count'].sum().unstack()
 print(z.query("Epithelial>=10 and MonoMac>=10 and T>=10").groupby(['o','block','reference_class']).size().unstack().fillna(0).astype(int).query('control>=5 or case>=5').to_string())
