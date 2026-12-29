"""Independent resolved epidermis and external plaque studies lacking concurrent controls."""

from analysis import *
import itertools, json

x, t = pd.read_pickle(W / "core23/private/study.pkl")["229605"]
v = t[t.title.str.contains("RNA H0")].copy()
x = x.loc[v.index, [g for g in x.columns if not g.startswith(("NEG_", "POS_"))]].copy()
who = v.title.str.extract("534-([0-9]+)")[0]
site = v.title.str.extract("EPI (NL|RES)")[0]
x.index = pd.MultiIndex.from_arrays([who, site], names=["who", "site"])
x = x[who.notna().values]
assert x.index.is_unique
a = x.xs("RES", level="site")
b = x.xs("NL", level="site")
d = (a - b).dropna()
assert len(d) == 13
# Only include program contrasts with a common, known marker set.
markers = {
    "Defense": "S100A7 S100A9 SERPINB3",
    "Interferon": "IFIT1 IFIT3 MX1 STAT1",
    "T cell effector": "GZMA GZMB GNLY PRF1",
    "Residency": "ITGAE CD69 ZNF683 ITGA1",
    "Type 17": "IL17A IL17F CCL20 IL22",
    "Lipid metabolism": "ELOVL3 FADS1 FADS2",
}
d = d.loc[:, d.std() > 0]
progs = pd.DataFrame({k: d[j.split()].mean(axis=1) for k, j in markers.items()})
z = d.join(progs)
out = infer([z])
raw = z.to_numpy()
sgn = np.array(list(itertools.product([-1.0, 1.0], repeat=13)))
out["p"] = (np.abs(sgn @ raw) >= abs(raw.sum(axis=0)) - 1e-9).mean(0)
out["family"] = np.where(out.feature.isin(markers), "Panel", "Gene")
out["q"] = out.groupby("family").p.transform(st.false_discovery_control)
out["above"] = (raw > 0).sum(axis=0)
out["markers"] = out.feature.map(markers).fillna(out.feature)
hits = pd.read_table(O / "Skin26_hits.tsv")
out["treated_hit"] = out.feature.isin(hits.feature)
ix = out.treated_hit
out["shared_q"] = np.nan
out.loc[ix, "shared_q"] = st.false_discovery_control(out.loc[ix, "p"])
save(out, "resolved")
print(out.nsmallest(6, "p").round(4).to_string(index=False))
print(out[out.family == "Panel"].round(4).to_string(index=False))
print("external", len(d.columns), ix.sum())
sig, terms, genes, data = pd.read_pickle(Q / "pairs.pkl")
x, m = pd.read_pickle(Q / "skin.pkl")
skin = pd.read_pickle(W / "follow/private/skin.pkl")
results = []
samples = {}
profiles = []
for c in extcodes:
    v = m[c]
    y = x[c]
    tr = skin[c]

    def z(y):
        b = y[v.week == 0]
        return (y - b.mean()) / b.std()

    a = {}
    for name in [
        "Reactive keratins",
        "Epidermal defense",
        "Proliferation",
        "Intestinal keratin set",
    ]:
        g = sig.at[name, "genes"].split("|")
        assert set(g) <= set(y)
        a[name] = z(y[g]).mean(axis=1)
    u = z(pd.DataFrame(a))
    assert np.isfinite(u).all().all()
    if c == "117239":
        label = tr.characteristics_json.str.extract(r'pasi75 response at week 12: ([^"]+)')[0].map(
            {"R": 1, "NR": 0}
        )
    elif c == "69967":
        label = tr.characteristics_json.str.extract(r'pasi75_w12: ([^"]+)')[0].map(
            {"R": 1, "NR": 0}
        )
    elif c == "193128":
        label = pd.to_numeric(
            tr.characteristics_json.str.extract(r'pasi_percent_change \(week12-week0\): ([^"]+)')[
                0
            ],
            errors="coerce",
        ).map(lambda t: float(t >= 75) if np.isfinite(t) else np.nan)
    else:
        label = pd.Series(np.nan, index=v.index)
    status = label.groupby(v.who).first()
    assert (label.groupby(v.who).nunique() <= 1).all()

    def take(w, r):
        s = v[v.week.eq(w) & v.ref.eq(r) & ~v.arm.eq("Placebo")]
        return u.loc[s.index].set_axis(s.who)

    base, ref, post = take(0, 0), take(0, 1), take(12, 0)
    ids = base.index.intersection(ref.index).intersection(post.index)
    status = status.loc[ids]
    print(c, len(ids), status.value_counts().to_dict())
    for group, idx in [
        ("All", ids),
        ("PASI75", ids[status.eq(1)]),
        ("Below PASI75", ids[status.eq(0)]),
    ]:
        if len(idx) < 4:
            continue
        for ep, r in [
            ("Baseline", base - ref),
            ("Vs baseline reference", post - ref),
            ("Lesion change", post - base),
        ]:
            w = r.loc[idx].copy()
            w["Defense vs keratins"] = w["Epidermal defense"] - w["Reactive keratins"]
            w["Defense vs proliferation"] = w["Epidermal defense"] - w["Proliferation"]
            samples[c, group, ep] = w
for group in ["All", "PASI75", "Below PASI75"]:
    for ep in ["Baseline", "Vs baseline reference", "Lesion change"]:
        studies = [c for c in extcodes if (c, group, ep) in samples]
        for name, cs in [("Pooled", studies)] + [("GSE" + c, [c]) for c in studies]:
            if len(cs) < 1 or (len(cs) == 1 and name == "Pooled"):
                continue
            r = infer([samples[c, group, ep] for c in cs])
            r["study"] = name
            r["group"] = group
            r["endpoint"] = ep
            r["q"] = st.false_discovery_control(r.p)
            results.append(r)
a = pd.concat(results)
save(a, "external")
print(
    a.query("study=='Pooled' and endpoint=='Vs baseline reference'").round(4).to_string(index=False)
)
pd.to_pickle((samples, z), Q / "external.pkl")
