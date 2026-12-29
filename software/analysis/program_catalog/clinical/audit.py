from analyses import *

idx = read(here / "panels.tsv")
assert idx.panel.is_unique
assert idx.groupby("figure").size().to_dict() == dict(F6=19, F7=18, S9=19, S10=18)
for r in idx.itertuples():
    assert (here.parent / r.data).is_file() and len(r.legend) > 20
    assert (here.parent / "output" / r.figure / "panels" / (r.panel + ".pdf")).is_file()


def table(k):
    return read(data / (k + ".tsv"))


assert len(table("verse_folds")) == 84 and len(table("verse_link")) == 204
assert len(table("ibdome_scores").query("index_visit")) == 186
assert len(table("ibdome_shared").query("q_adj<0.05")) == 10
hits = table("paired_permutation").query("q<.05")
assert set(zip(hits.dx, hits.program)) == {("CD", "PF003"), ("CD", "PF007"), ("UC", "PF002")}
assert len(table("disease_triads").query("q_conj<.05")) == 0
rev = table("reversal").query("direction_q<.05")
assert len(rev) == 8 and set(rev.program) == set(table("matched_genes").query("q<.05").program)
assert list(table("reference_persistence").query("q<.05").program) == ["PF009"]
assert set(table("skin_control").query('q<.05 and contrast=="dN"').program) == {"PF006", "PF011"}
z = table("tissue_models").query('program=="MP_MonoMac_03"')
assert z.block.nunique() == len(z) == 16 and z.disease_id.nunique() == 7 and (z.effect < 0).all()
q = rd("long_skin")
assert (q.switch12.sum(), q.switch52.sum(), (q.switch12 * q.switch52).sum()) == (17, 12, 8)
print("Verified 74 panels and key assay mappings, comparisons and study-level estimates")
st = read(here / "stats.tsv")
assert len(st) == 74 and st.panel.is_unique and set(st.panel) == set(idx.panel)
for x in st.itertuples():
    assert (here.parent / x.data).is_file()
    assert x.test.strip() and x.detail.strip()
m = table("conditional_meta_main")
assert len(m) == 33 and set(m.query("q<.05").program) == {"PF003", "PF019", "PF025", "PF030"}
assert (
    len(table("conditional_meta_product")) == 99
    and table("conditional_meta_product").q.min() > 0.05
)
assert (
    len(table("conditional_predictions")) == 186
    and table("conditional_predictions").site_idx.is_unique
)
assert table("conditional_holdout").q.min() > 0.05
ex = table("external_effects").query(
    "program=='Joint' and model=='base' and target=='case' and used"
)
assert ex.block.nunique() == len(ex) == 16 and ex.cases.sum() == 1088 and ex.reference.sum() == 214
assert np.isclose(ex.beta.mean(), 1.361995503)
e = (
    table("external_effects")
    .query("target=='active' and model=='immune' and program=='Joint'")
    .set_index("dx")
)
assert np.isclose(e.loc["UC", "beta"], 1.3081, atol=0.0001) and e.loc["UC", "q"] < 1e-6
assert np.isclose(e.loc["CD", "beta"], -0.0800, atol=0.0001) and e.loc["CD", "q"] > 0.7
assert len(table("coupling_adjusted")) == 91 and len(table("coupling_points")) == 91 * 93
assert len(table("gut_tx_points").query("program=='Joint'")) == 171
assert len(table("gut_tx_tests")) == 40
print("Verified clinical test registry and new endpoints")
