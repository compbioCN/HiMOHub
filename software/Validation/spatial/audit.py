"""Check denominators, signs and inferential families after a replay."""
from analyze import *
m=read('panel')
u=read('units')
c=read('cosmx')
s=read('specimens')
z=m[m.gene!='S100A8+A9']
assert (len(z),z.program.nunique(),z.gene.nunique())==(67,6,64)
assert len(c)==1082 and c[c.gate=='immune'].qc.sum()==847698
assert not u.duplicated(['study','unit','gene','program']).any()
assert sum(z.q<.05)==21 and z[z.both_q<.05].gene.tolist()==['IL32']
a=z.loc[z.gene=='IL32'].iloc[0]
assert [a.skin_n,a.uc_n,a.cd_n,a.skin1_n,a.skin2_n]==[7,8,17,12,9]
assert abs(a.both_q-67/6435)<1.e-8
assert len(read('cd_crosswalk').query('status=="retained"'))==18
k=read('IL32_comparator')
assert len(k)==17 and (k[cos_skin]<k[cos_uc]).all() and (k.vis_skin<k[v_cd]).all()
for study,ref in [(cos_skin,3.746621687),(cos_uc,.3720065862),(cos_mixed,1.05474283)]:
    assert np.isclose(2**u[(u.study==study)&(u.gene=='S100A8+A9')].log2OR.mean(),ref)
w=read('atlas_studies')
v=read('atlas_tests')
assert w.source.nunique()==13 and w.donors.sum()==553
assert w[w.organ=='Skin'].delta_median.max()<w[w.organ=='Intestine'].delta_median.min()
assert len(v.query('subset=="all" and q<.05'))==2
assert len(read('xenium_bridge').query('study=="GSE294965"'))==30
print('PASS. Matched CosMx gates and S100 benchmark, 67 transcript allocations, 553 donor codes, 13 atlas source groups, 30 kidney comparisons.')
