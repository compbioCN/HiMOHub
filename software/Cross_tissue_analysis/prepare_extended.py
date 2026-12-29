"""Read the companion figure source tables when provided separately."""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
here=Path(__file__).resolve().parent/'HiMOHub_step37'
src=Path(sys.argv[1])
def load(figure,sheet):
    return pd.read_excel(src/({5:'EDFig6.xlsx',6:'SupFig28.xlsx'}[figure]),sheet_name=sheet,engine='openpyxl')
def save(table,directory,name):
    table.to_csv(here/directory/(name+'.tsv'),index=False,sep='\t')
q=load(5,'A paired scores').rename(columns={'Interferon response':'PF004','S100 inflammatory response':'PF011'})
q=q[['job','donor','PF004','PF011']]
assert len(q)==20 and q.donor.nunique()==10 and q.groupby('donor').job.nunique().eq(2).all()
assert pd.api.types.is_integer_dtype(q.donor)
save(q.sort_values(['job','donor']),'regulation','atac_scores')
for name,n,cols in [
    ('RNA_map',1384,'x y myeloid_neighbors IFN S100'),
    ('IF_map',1010,'x y CD45 CD68 PanCK'),
    ('units',126,'study unit group lineage program gap tissue'),
    ('IF_specimens',62,'project record target near far')]:
    sample=load(6,name)[cols.split()]
    assert len(sample)==n
    if name=='units':assert pd.api.types.is_integer_dtype(sample.unit)
    if name=='IF_specimens':assert sample.record.nunique()==24 and pd.api.types.is_integer_dtype(sample.record)
    save(sample,'spatial',name)
print('Local plot inputs prepared from figure source workbooks.')
