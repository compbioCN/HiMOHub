"""Recount the eight assay groups separately from the catalogue status and disease labels."""
import pandas as pd
from pathlib import Path
import sys

if not __debug__:
    raise SystemExit("Checks require assertions. Run without the -O option.")

w=pd.ExcelFile(sys.argv[1])
d=pd.read_table(Path(__file__).with_name('registrations.tsv'))
assert d.registration.nunique()==len(d)==3151
d['disease']=d.diseases.str.split(' | ',regex=False)
x=d.explode('disease',ignore_index=True)
assert not x.duplicated(['disease','registration']).any()
rules=w.parse('Rules')
for r in rules.itertuples():
    ok=x.assay.isin(r.assays.split(' | ')) & (x.status==r.status)
    assert x.loc[ok,'registration'].nunique()==r.unique_registrations
    assert 'panel_group' not in x or x.loc[ok,'panel_group'].isna().all()
    x.loc[ok,'panel_group']=r.panel_group
counts=x.groupby(['disease','panel_group']).registration.nunique().unstack().reindex(index=sorted(x.disease.unique()),columns=rules.panel_group).fillna(0).astype(int)
labels=w.parse('Eligible_counts').set_index('disease').label
assert len(labels)==len(counts)==59
pd.testing.assert_frame_equal(counts,w.parse('Eligible_counts').set_index('disease').drop(columns='label').loc[counts.index],check_names=False,check_dtype=False)
f=counts[counts['sc/snRNA']>=10].sort_values('sc/snRNA',ascending=False,kind='stable').rename(index=labels.to_dict()).T
assert f.shape==(8,12)
pd.testing.assert_frame_equal(f,w.parse('Panel_E').set_index('Assay'),check_names=False,check_dtype=False)
print('Figure 1E. All 96 heat map values passed.')
