from source import *

s = read(base / "program_families/portal/derived/family_scores.tsv")
s = s[s.signature.isin(["PF003", "PF004", "PF011", "PF048"])]
save(s, "spatial_scores")
v = load("neighbor_tests")
rows = []
for k, h in v.groupby(["k", "group", "density_matched"]):
    rows.append([*k, h.excess.median(), *summary(h.excess)])
r = bh(pd.DataFrame(rows, columns="k group matched median n mean lo hi p".split()))
save(r, "density_test")
print(r.query("k==8 and matched==1").to_string(index=False))
q = load("transfers_joint")
w = load("transfers").query("in_model")
assert w.groupby(["site", "dx", "block", "family"]).size().max() == 1
print("tests", len(q), len(q[q.q < 0.05]))
f = load("pf_both").query("pooled_q<.05")
for row in f.itertuples():
    a = load("pf_paired").query("family==@row.family")
    for gland, g in a.groupby(a.cohort == "SS"):
        assert len(g) == (18 if gland else 16)
        assert np.sign(g.delta.median()) == np.sign(g.delta.mean())
        assert g.delta.abs().nunique() == len(g) and g.delta.ne(0).all()
