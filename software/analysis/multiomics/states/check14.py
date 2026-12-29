"""Numerical consistency and PDF checks for F9 and S15. Never changes the plots."""

from groups import *
import json
import qa_pdf


def rd(n):
    return pd.read_table(n + ".tsv", dtype={"dx": str, "idx": str})


def equal(a, b):
    np.testing.assert_allclose(a, b, rtol=2e-6, atol=2e-9)


check = []


def passed(name, n):
    check.append(dict(test=name, n=n, status="pass"))


r = rd("within").query('axis=="Load" and program==@U and dx in @K')
records = rd("patient_scores")
assert r.block.nunique() == len(r) == 78 and r.n.sum() == 5175
assert r.groupby("arm").n.sum().to_dict() == {"Blood": 2703, "Local": 2472}
for row in r.itertuples():
    h = records[records.idx == row.idx]
    assert len(h) == row.n
    equal(h["Load"].corr(h[U]), row.r)
s = rd("summary").query('axis=="Load" and program==@U').iloc[0]
B = r.pivot_table(index="dx", columns="arm", values="r")
assert len(B) == 11 and min(B.Local) > 0 and max(B.Blood) < 0
equal(s.blood, B.Blood.mean())
equal(s.local, B.Local.mean())
equal(s.delta, (B.Local - B.Blood).mean())
equal(s.p, st.ttest_rel(B.Local, B.Blood).pvalue)
equal(s.permutation, 2 / 2**11)
passed("Case-series Pearson correlations, 11 diagnosis means and sign flips", len(r))
for g, x in rd("summary").groupby("group"):
    for c in ["p", "permutation"]:
        equal(st.false_discovery_control(x[c]), x["q_" + c])
for name in [
    "tracking",
    "tracking_difference",
    "cell_correlation",
    "paired_difference",
    "mucosa_correlation",
    "trial_correlation",
    "individual_genes",
    "matched_tracking",
    "gene_vs_rest",
]:
    d = rd(name)
    equal(st.false_discovery_control(d.p), d.q)
    passed("BH " + name, len(d))
z1 = rd("paired_cells")
x = rd("cell_correlation").query("model=='Unadjusted'")
for site, v in z1.groupby("site"):
    assert v.pair.nunique() == len(v) == 64
    for _, row in x.query("site==@site").iterrows():
        equal(row.r, v.Load.corr(v[row.feature]))
equal(
    rd("paired_difference").iloc[0].delta,
    z1.query("site=='ileum'").Load.corr(z1.query("site=='ileum'").Cytotoxic)
    - z1.query("site=='blood'").Load.corr(z1.query("site=='blood'").Cytotoxic),
)
passed("IBDverse unadjusted correlations", len(x))
x = rd("mucosa_correlation")
m = rd("mucosa_participants")
for _, r0 in x.iterrows():
    y = m[(m.dx == r0.dx) & (m.model == r0.model)]
    assert len(y) == r0.n
    equal(r0.r, y.Load.corr(y[r0.feature]))
passed("IBDome covariate adjustment", len(x))
x = rd("trial_correlation").query('model=="Arm"')
tx = rd("trial_participants")
assert len(tx) == 286
for _, r0 in x.iterrows():
    y = tx[tx.series == r0.series].copy()
    assert len(y) == r0.n
    val = y[["Load", r0.feature]] - y.groupby("active")[["Load", r0.feature]].transform("mean")
    equal(r0.r, val.Load.corr(val[r0.feature]))
passed("Paired change correlations within arms", len(x))
h = rd("heldout")
d = rd("density_modes")
f0 = rd("phenotype_transfer")
assert h.converged.all() and len(d) == 27 and (d.n_modes == 1).all()
for _, r0 in f0.iterrows():
    y = h[(h.setting == r0.setting) & (h.k == r0.k) & (h.covariance == r0.covariance)]
    assert y.n.sum() == r0.n and y.held_out.nunique() == r0.n_holdouts
    equal(y[r0.contrast].mean(), r0["mean"])
passed("Held-out model summaries", len(f0))
d = pd.read_table(V / "donor_scores.tsv")
axes = rd("heldout_axes")
hold = rd("projection_heldout")
assert len(d) == len(hold) == 309
for label, r0 in d.groupby("source"):
    for j, component in enumerate("xyz"):
        vals = r0.iloc[:, 5:13]
        t = (
            axes[(axes.held_out == label) & (axes.component == j + 1)]
            .set_index("name")
            .loc[vals.columns]
        )
        tgt = hold[hold.source == label][component].values
        equal(((vals - d[d.source != label].iloc[:, 5:13].mean()) @ t.weight).values, tgt)
passed("Within-panel held-out scores for five sources", len(hold))
for a, b in [("matched_points", "matched_tracking"), ("gene_points", "individual_genes")]:
    y = rd(a)
    keys = ["feature", "subset", "matched_to"] if a == "matched_points" else ["gene", "subset"]
    stats = rd(b).set_index(keys)
    for group, v in y.groupby(keys):
        assert len(v) == v.pair.nunique() == 64
        equal(v.blood.corr(v.ileum), stats.loc[group].r)
    passed("Matched cohort correlations " + b, len(stats))
pan = rd("panels")
stats = rd("stats")
for fig in ["F9", "S15"]:
    bad, docs, images = qa_pdf.audit(fig, qa_pdf.D / "output")
    assert not bad, bad
    keys = set(json.loads((qa_pdf.D / "output" / fig / (fig + ".json")).read_text())["boxes"])
    for t in [pan, stats]:
        for u in t[t.panel.isin([fig + k for k in keys])].itertuples():
            assert (Path("..") / u.data).is_file()
        assert set(fig + k for k in keys) <= set(t.panel)
    passed("Composite, embedded fonts, labels, crop and panel references " + fig, len(docs))
print(tab("qa14", check).to_string(index=False))
