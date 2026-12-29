from panels22 import *
import sys

sys.path.insert(0, str(V / "patients"))
import query as iq

t, x, p = pd.read_pickle(Q / "gut.pkl")
h = iq.hist[iq.hist.proc == "biopsy"].groupby(["pid", "visit"]).h.max()
t = t.join(h.rename("peak"), on=["pid", "visit"])
t.loc[t.dx == "Ref", "peak"] = 0
assert t.peak.notna().all()
assert (t.peak >= t.h).all()
t["uc"] = t.dx.eq("UC").astype(float)
t["cd"] = t.dx.eq("CD").astype(float)
t = t.join(pd.get_dummies(t.batch, prefix="batch", drop_first=True, dtype=float))
t["compartment"] = t.dx + " " + t.arm
t["nonzero"] = (~t.zero).astype(float)
t["elsewhere"] = (t.zero & t.peak.gt(0)).astype(float)
t["IBD"] = t.dx.ne("Ref").astype(float)
t["Zero"] = t.arm.eq("Zero").astype(float)
t["Positive"] = t.arm.eq("Positive").astype(float)
t["All clear"] = t.Zero * (1 - t.elsewhere)
t["CD zero"] = t.cd * t.Zero
t["UC zero"] = t.uc * t.Zero
print(
    "samples",
    pd.crosstab(t.compartment, t.elsewhere),
    t.groupby(["compartment", "elsewhere"]).pid.nunique(),
)
sig = dict(panels)
sig["Effector"] = "GZMA GZMB GZMH PRF1 GNLY CCL5".split()
sig["Tcell"] = "CD3D CD3E CD3G CD2 CD247 TRBC1 TRBC2 CD7".split()
sig["Leukocyte"] = ["PTPRC"]
ser = {
    "CXCL9/10/11": ["CXCL9", "CXCL10", "CXCL11"],
    "CD5/6/8A": ["CD5", "CD6", "CD8A"],
    "S100A12/IL8": ["EN-RAGE", "IL8"],
    "MMP1/10": ["MMP-1", "MMP-10"],
}
rows = []
for k, genes in sig.items():
    v = x.columns.intersection(genes)
    t[k] = z(z(x[v]).mean(axis=1))
    rows.append([k, "RNA", len(v), len(genes), "|".join(v)])
for k, genes in ser.items():
    u = t[t.blood].drop_duplicates(["pid", "visit"])
    assert not u[genes].isna().any().any()
    a = t.loc[t.blood, genes]
    s = ((a - u[genes].mean()) / u[genes].std(ddof=0)).mean(1)
    ref = s.loc[u.index]
    t.loc[t.blood, k] = (s - ref.mean()) / ref.std(ddof=0)
    rows.append([k, "Serum", len(genes), len(genes), "|".join(genes)])
save(
    "Quiet_programs",
    pd.DataFrame(rows, columns=["program", "source", "available", "total", "genes"]),
)


def reg(a, y, terms, covs):
    d = a.dropna(subset=terms + [y] + covs).copy()
    keep = ["constant"] + terms
    d["constant"] = 1.0
    for s in covs:
        if np.linalg.matrix_rank(d[keep + [s]].values.astype(float)) > len(keep):
            keep.append(s)
    assert len(keep) == np.linalg.matrix_rank(d[keep].values.astype(float))
    r = sm.WLS(d[y], d[keep].astype(float), weights=1 / d.groupby("pid").pid.transform("size")).fit(
        cov_type="cluster", cov_kwds={"groups": d.pid}, use_t=True
    )
    return [
        dict(
            measure=y,
            term=j,
            samples=len(d),
            people=d.pid.nunique(),
            beta=r.params[j],
            lo=r.conf_int().loc[j, 0],
            hi=r.conf_int().loc[j, 1],
            p=r.pvalues[j],
        )
        for j in terms
    ]


rnac = ["age", "female", "Berlin", "ileal", "batch_b2", "batch_b3", "batch_b4"]
serc = ["age", "female", "Berlin"]
ts = t[t.blood].sort_values("h", ascending=False).drop_duplicates(["pid", "visit"]).copy()
ts["Zero"] = ts.IBD * ts.peak.eq(0)
ts["Positive"] = ts.IBD * ts.peak.gt(0)
ts["CD zero"] = ts.cd * ts.Zero
ts["UC zero"] = ts.uc * ts.Zero
sets = [("RNA", t, sig, rnac), ("Serum", ts, ser, serc)]
rows = []
ds = []
for label, d, terms, cvs in sets:
    for f in [
        "Zero",
        "Positive",
        "CD zero",
        "UC zero",
        "elsewhere",
        "All clear",
        "IBD",
        "Reference",
    ]:
        if f in ["elsewhere", "All clear"] and label == "Serum":
            continue
        if f == "Reference":
            d = d.assign(Reference=1 - d.IBD)
        z0 = d[d[f] > 0]
        ds.append(
            dict(
                source=label,
                category=f,
                n=len(z0),
                people=z0.pid.nunique(),
                visits=z0.groupby(["pid", "visit"]).ngroups,
            )
        )
    for y in terms:
        for model, vars in [
            ("Combined", ["Zero", "Positive"]),
            ("Disease", ["CD zero", "UC zero", "Positive"]),
            ("Other sites", ["All clear", "elsewhere", "Positive"]),
        ]:
            if model == "Other sites" and label == "Serum":
                continue
            for row in reg(d, y, vars, cvs):
                rows.append(dict(source=label, model=model, **row))
        if label == "RNA":
            for row in reg(
                d[d.tissue.isin(["ileum", "colon descending", "colon"])],
                y,
                ["Zero", "Positive"],
                cvs,
            ):
                rows.append(dict(source=label, model="Shared sites", **row))
print(save("Quiet_counts", ds).to_string(index=False))
h = save("Quiet_effects", rows, ["model"])
print(h.query("model=='Combined'").round(3).to_string(index=False))
print(
    h.query("model=='Other sites' and term!='Positive' and q<.05").round(3).to_string(index=False)
)
rows = []
for k, df in [
    ("IBD", t[t.blood & (t.IBD > 0)]),
    ("Zero", t[t.blood & (t.Zero > 0)]),
    ("All clear", t[t.blood & (t["All clear"] > 0)]),
]:
    for y in panels:
        for s in ser:
            for r in reg(df, y, [s], rnac + ["uc", "nonzero", "elsewhere"]):
                rows.append(dict(scope=k, **r))
v = save("Quiet_serum", rows, ["scope"])
print(v[v.q < 0.05].round(3).to_string(index=False))
pd.to_pickle((t, ts), Q / "gut_scores.pkl")

# Direct tissue–serum comparison across histological states. Same-visit pairs only.
rmap = {
    "IFN": "CXCL9/10/11",
    "Cytotoxic": "CD5/6/8A",
    "Myeloid": "S100A12/IL8",
    "Stress": "MMP1/10",
    "Effector": "CD5/6/8A",
}
rows = []
for scope in ["Whole visit", "Index site", "Whole visit UC", "Whole visit CD"]:
    u = t[t.blood & (t.IBD == 1)].copy()
    if scope != "Index site":
        u = u[u.elsewhere == 0]
    if scope.endswith(" UC") or scope.endswith(" CD"):
        u = u[u.dx == scope[-2:]]
    for k, s in rmap.items():
        if k == "Stress":
            continue
        u["Tissue"] = u[k]
        u["Serum"] = u[s]
        u["Difference"] = u[k] - u[s]
        for nam in ["Tissue", "Serum", "Difference"]:
            for r in reg(u, nam, ["Positive"], rnac + ["uc"]):
                rows.append(dict(scope=scope, program=k, panel=s, **r))
yt = save("Quiet_gap", rows, ["scope"])
print(yt.query("scope=='Whole visit'").round(4).to_string(index=False))
# Serum protein screen
rows = []
for scope, d in [("All", ts[ts.IBD == 1]), ("CD", ts[ts.dx == "CD"]), ("UC", ts[ts.dx == "UC"])]:
    for k in p:
        z0 = d[d[k].notna()].copy()
        if z0.shape[0] < len(d) * 0.8 or min(z0.Zero.sum(), z0.Positive.sum()) < 10:
            continue
        z0[k] = z(z0[k])
        for r in reg(z0, k, ["Positive"], serc + ["uc"]):
            rows.append(dict(scope=scope, **r))
w = save("Quiet_screen", rows, ["scope"])
print(w.sort_values("p").head(10).round(4).to_string(index=False))

# Identical tissue targets and serum proteins.
rows = []
pr = {}
for k, rg, sg in [
    ("S100 pair", ["S100A12", "CXCL8"], ["EN-RAGE", "IL8"]),
    ("CXCL pair", ["CXCL9", "CXCL10"], ["CXCL9", "CXCL10"]),
    ("Four", ["CXCL9", "CXCL10", "S100A12", "CXCL8"], ["CXCL9", "CXCL10", "EN-RAGE", "IL8"]),
]:
    for scope in ["All", "CD", "UC", "Index", "All sites"]:
        u = t[t.blood & (t.IBD == 1)].copy()
        if scope != "All sites":
            u = u[u.elsewhere == 0]
        if scope in ["CD", "UC"]:
            u = u[u.dx == scope]
        if scope == "Index":
            u = u.sort_values(["pid", "visit", "tissue"]).drop_duplicates("pid")
        a = x.loc[u.index, rg]
        b = u[sg]
        u["RNA"] = z(z(a).mean(1))
        u["Protein"] = z(z(b).mean(1))
        u["Gap"] = u.RNA - u.Protein
        for n in ["RNA", "Protein", "Gap"]:
            for r in reg(u, n, ["Positive"], rnac + ["uc"]):
                rows.append(dict(scope=scope, program=k, **r))
        pr[(k, scope)] = u
pd.to_pickle(pr, Q / "cross.pkl")
print(
    save("Quiet_matched", rows, ["scope"])
    .query('scope=="All" or (program=="S100 pair" and measure=="Gap")')
    .round(4)
    .to_string(index=False)
)
# Expanded longitudinal serum and biopsy registry. Repeated visits remain within patient.
t0 = (
    iq.hist.query('proc=="biopsy"')
    .groupby(["pid", "visit"])
    .injury.max()
    .reset_index()
    .merge(iq.blood, on=["pid", "visit"], validate="1:1")
    .sort_values(["pid", "visit"])
)
z0 = t0.copy()
measures = {
    "S100 pair": ["EN-RAGE", "IL8"],
    "CXCL pair": ["CXCL9", "CXCL10"],
    "Four": ["CXCL9", "CXCL10", "EN-RAGE", "IL8"],
    "CD5/6/8A": ["CD5", "CD6", "CD8A"],
    "MMP1/10": ["MMP-1", "MMP-10"],
}
for k, gg in measures.items():
    z0[k] = z(z(t0[gg]).mean(axis=1))
multi = z0[z0.groupby("pid").visit.transform("size") > 1].copy()
t0 = multi.groupby("pid").first()
t1 = multi.groupby("pid").last()
rows = []
for k in measures:
    for which, mask in [
        ("Positive to zero", (t0.injury > 0) & (t1.injury == 0)),
        ("Positive to positive", (t0.injury > 0) & (t1.injury > 0)),
        ("Zero to zero", (t0.injury == 0) & (t1.injury == 0)),
    ]:
        rows.append(dict(program=k, visit_pair=which, **test((t1[k] - t0[k])[mask])))
print(save("Quiet_longitudinal", rows).round(3).to_string(index=False))
