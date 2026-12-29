"""External bulk projection of fixed annotation markers. This measures transcript balance only."""

from design import *
import sys

sys.path.insert(0, str(H / "program_catalog/discovery"))
import transfer as tr

F = clust.at["T.09", "markers"].split("|")
M = clust.at["T.13", "markers"].split("|")
tr.genes = F + M
assert len(set(tr.genes)) == 12
x = read(D / "balance_source.tsv")
omit = set(I.index)
out = []
audit = []
for r in tr.plans.itertuples():
    if r.project in omit or r.design != "case_ref":
        continue
    X, t = tr.design(r)
    f = [g for g in F if g in t]
    m = [g for g in M if g in t]
    audit.append(
        dict(
            project=r.project,
            idx=r.idx,
            matched_f=len(f),
            matched_m=len(m),
            n1=int(r.n1),
            n0=int(r.n0),
            assay=r.assay,
        )
    )
    if min(len(f), len(m)) < 4:
        continue
    a = t[f].mean(1)
    b = t[m].mean(1)
    Z = np.column_stack([a, b, a - b])
    sd = Z.std(axis=0, ddof=1)
    if min(sd) < 1e-8:
        continue
    v = tr.fit(X, Z / sd, r.covariates == "pair", t.index)
    arm = "Blood" if r.compartment in ["Blood", "PBMC", "Leukocytes"] else "Local"
    for j, k in enumerate(["Treg", "MAIT", "Difference"]):
        out.append(
            dict(
                idx=r.idx,
                block=r.block,
                project=r.project,
                dx=r.disease_id,
                diagnosis=r.disease,
                tissue=r.compartment,
                arm=arm,
                assay=r.assay,
                unit=r.unit,
                n_case=int(r.n1),
                n_ref=int(r.n0),
                minimum=min(int(r.n1), int(r.n0)),
                n=int(r.n1) + int(r.n0),
                genes_f="|".join(f),
                genes_m="|".join(m),
                test=k,
                delta=v[0][j],
                lo=v[1][j],
                hi=v[2][j],
                p=v[3][j],
            )
        )
write(pd.DataFrame(audit), D / "projection_screen.tsv")
d = pd.DataFrame(out).sort_values(["minimum", "n", "idx"], ascending=[False, False, True])
d["q"] = stats.false_discovery_control(d.p.values)
write(d, D / "projection.tsv")
sel = d.drop_duplicates(["block", "test"])
write(sel, D / "projection_source.tsv")
res = []
for label, b in [
    ("All", sel),
    ("Blood", sel[sel.arm.eq("Blood")]),
    ("Local", sel[sel.arm.eq("Local")]),
]:
    for key, m in b.groupby("test"):
        t = m.delta
        conf = stats.ttest_1samp(t, 0).confidence_interval()
        res.append(
            dict(
                arm=label,
                test=key,
                sources=len(t),
                n_case=m.n_case.sum(),
                n_ref=m.n_ref.sum(),
                pos=t.gt(0).sum(),
                median=t.median(),
                avg=t.mean(),
                lo=conf.low,
                hi=conf.high,
                p_sign=stats.binomtest(t.gt(0).sum(), len(t)).pvalue,
                p_mean=stats.ttest_1samp(t, 0).pvalue,
            )
        )
a = pd.DataFrame(res)
for k in ("sign", "mean"):
    a["q_" + k] = stats.false_discovery_control(a["p_" + k].values)
print(a.round(7).to_string(index=False))
write(a, D / "projection_summary.tsv")
