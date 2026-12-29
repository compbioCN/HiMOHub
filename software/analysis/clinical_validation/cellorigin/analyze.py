"""Disentangle measured cell frequency and expression within cells in paired CD."""

import itertools, math, pickle
from pathlib import Path
from scipy import sparse, stats
import numpy as np, pandas as pd, statsmodels.api as sm

D = Path(__file__).resolve().parent
R = D.parents[1]
A = R / "paired_tissues"
C = R / "program_discovery/discovery"
Q = D / "public"
rng = np.random.default_rng(43121)


def save(df, key):
    d = pd.DataFrame(df)
    if "p" in d and "q" not in d:
        d["q"] = d.groupby("family").p.transform(stats.false_discovery_control)
    d.to_csv(Q / (key + ".tsv"), sep="\t", index=False, float_format="%.10g")
    return d


for k in ("paired", "coverage", "source"):
    save(pd.read_table(A / f"csf/public/{k}.tsv"), "csf_" + k)
for k in ("lineages", "myeloid"):
    save(pd.read_table(A / f"paired/public/{k}.tsv"), "cd_" + k)
df = pickle.load(open(A / "paired/local/scores.pkl", "rb"))[0]["IBDverse CD"].copy()
ids = df.index
n = len(df)
assert n == 64
t = pd.read_table(C / "units.tsv.gz", dtype=str)
gs = {
    "Local": "CXCL9 CXCL10 S100A12 CXCL8",
    "S100": "S100A8 S100A9 VCAN FCN1",
    "C1Q": "C1QA C1QB C1QC",
    "Lipid": "APOE LPL TREM2 GPNMB APOC1 LIPA",
    "Early": "AREG ATF3 CCL2 CCL20 CCL3 CCL4 CSF3 CXCL1 CXCL2 CXCL3 IL1B IL6 PTGS2 RGS1",
    "IFN": "ISG15 IFIT1 IFIT2 IFIT3 MX1 OAS1 OAS2 IFI44L",
    "Effector": "GZMA GZMB GZMH PRF1 GNLY CCL5",
    "Matrix": "LYVE1 SELENOP F13A1 MRC1 CD163 FOLR2",
}
G = {k: v.split() for k, v in gs.items()}
genes = sum(G.values(), [])
assert len(set(genes)) == len(genes)
save([dict(panel=k, gene=g) for k, gg in G.items() for g in gg], "markers")


def load(site):
    h = C / "counts" / ("0e5c75_" + site)
    tb = t[(t.p == "0e5c75_" + site) & t.donor.isin(ids)]
    x = sparse.load_npz(h.with_suffix(".npz"))[tb.id.astype(int).values]
    gene_names = pd.read_table(R / "reference_atlas/core/genes.tsv").gene.values[
        np.load(h.with_suffix(".genes.npy"))
    ]
    assert (x.sum(1).A1 == tb.depth.astype(int)).all()
    ix = pd.Index(gene_names).get_indexer(genes)
    assert min(ix) >= 0
    out = tb[["donor", "cluster", "dn", "depth"]].copy()
    out[genes] = x[:, ix].toarray()
    out[["dn", "depth"]] = out[["dn", "depth"]].astype(int)
    return {
        k: a.drop(columns="cluster").set_index("donor").reindex(ids, fill_value=0).astype(float)
        for k, a in out.groupby("cluster")
    }


def cpm(r):
    return 1e6 * r[genes].div(r.depth, axis=0)


def mean(r, g):
    return np.log2(1 + cpm(r)[G[g]]).mean(axis=1)


mm = load("ileum")
bb = load("blood")
x = mm["Total"]
m = mm["MonoMac"]
o = x - m
q = m.dn / x.dn
f = m.depth / m.dn / (o.depth / o.dn)
assert np.allclose(q, df.MonoMac_share)
assert (mm["Total"].dn.sum(), bb["Total"].dn.sum()) == (165296, 315396)
# Symmetric Shapley values on the exact score including nonlinear transformation.
# Replace four inputs between every ordered pair of real donors, then average over references.
expr = np.log2(1 + cpm(x)[G["Local"]]).to_numpy()
mu = expr.mean(0)
std = expr.std(0)
scale = ((expr - mu) / std).mean(1).std()


def feature(mask):
    v = []
    for j, w in enumerate(
        [
            q.to_numpy()[:, None],
            f.to_numpy()[:, None],
            cpm(m)[G["Local"]].to_numpy(),
            cpm(o)[G["Local"]].to_numpy(),
        ]
    ):
        v.append(w[:, None, :] if (mask >> j) & 1 else w[None, :, :])
    p, r, a, b = v
    c = (p * r * a + (1 - p) * b) / (p * r + 1 - p)
    return (np.log2(1 + c) - mu) / std / scale


F = [feature(j) for j in range(16)]
assert np.allclose(F[15].mean(axis=2).ravel(), df.l, atol=1e-6)
factors = ["Fraction", "RNA depth", "Myeloid RNA", "Other RNA"]
con = np.zeros((n, n, 4, 4))
for j in range(4):
    for k in range(16):
        if not (k >> j) & 1:
            con[:, :, j, :] += (F[k + (1 << j)] - F[k]) / (4 * math.comb(3, k.bit_count()))
assert np.max(abs(con.sum(2) - (F[15] - F[0]))) < 1e-10
assert np.allclose(con + con.transpose(1, 0, 2, 3), 0)
X = con.mean(1).mean(-1)
assert np.allclose(X.sum(1), df.l, atol=1e-6)
df[factors] = X
np.savez_compressed(D / "data/decomposition.npz", components=con, observed=expr)
h = (df.high & df.low).to_numpy()
a = (~df.high & df.low).to_numpy()
hi = df.inflamed.astype(bool).values
assert h.sum() == 10 and a.sum() == 22
res = []
for comparison, mask, ref in [
    ("Serum low", h, a),
    ("Inflammation", hi, ~hi),
    ("All high", df.high.values, ~df.high.values),
]:
    ia, ib = np.where(mask)[0], np.where(ref)[0]
    pairs = con[ia][:, ib]
    assert np.allclose(pairs.mean(-1).sum(2).mean(), df.l[mask].mean() - df.l[ref].mean())
    v = 10000
    w1 = rng.multinomial(len(ia), np.full(len(ia), 1 / len(ia)), v) / len(ia)
    w0 = rng.multinomial(len(ib), np.full(len(ib), 1 / len(ib)), v) / len(ib)
    boot = np.einsum("za,abkg,zb->zkg", w1, pairs, w0, optimize=True)
    for j, gene in enumerate(G["Local"] + ["Composite"]):
        raw = pairs[:, :, :, j] if j < 4 else pairs.mean(-1)
        bootraw = boot[:, :, j] if j < 4 else boot.mean(-1)
        av = raw.mean((0, 1))
        for w, name in enumerate(factors + ["Total"]):
            val = av[w] if w < 4 else av.sum()
            samples = bootraw[:, w] if w < 4 else bootraw.sum(-1)
            lo, up = np.quantile(samples, [0.025, 0.975])
            res.append(
                dict(
                    comparison=comparison.replace("Serum", "Blood"),
                    component=name,
                    gene=gene,
                    n1=len(ia),
                    n0=len(ib),
                    difference=val,
                    lo=lo,
                    hi=up,
                    proportion=val / av.sum(),
                )
            )
r = save(res, "components")
print(r.query("gene=='Composite'").round(3).to_string(index=False))


# Quantify how much each component covaries with local RNA after accounting for blood.
def variance(c, b):
    y = c.sum(1)
    cv = b - b.mean()
    resid = y - y.mean() - cv * ((y @ cv) / (cv @ cv))
    return resid @ c / (resid @ resid)


def evaluate(indices):
    cc = con.mean(-1)[indices][:, indices].mean(axis=1)
    return variance(cc, df.b.values[indices])


r0 = evaluate(np.arange(n))
boots = []
C0 = con.mean(-1)
for part in range(25):
    ip = rng.integers(0, n, (200, n))
    for s in ip:
        boots.append(variance(C0[s][:, s].mean(1), df.b.values[s]))
assert np.isclose(r0.sum(), 1)
print(
    save(
        [
            dict(
                component=k,
                n=n,
                share=v,
                lo=np.quantile(np.asarray(boots)[:, j], 0.025),
                hi=np.quantile(np.asarray(boots)[:, j], 0.975),
            )
            for j, (k, v) in enumerate(zip(factors, r0))
        ],
        "variation",
    )
)
# Matched lineage and subgroup summaries.
data = []
for cell in ["MonoMac.05", "MonoMac.13", "MonoMac.15", "MonoMac.08", "MonoMac.07"]:
    sub = mm[cell]
    df[cell] = sub.dn / m.dn
    for marker in genes:
        data.append(
            dict(
                cell=cell,
                cells=int(sub.dn.sum()),
                donors=int((sub.dn > 0).sum()),
                gene=marker,
                pooled_cpm=1e6 * sub[marker].sum() / sub.depth.sum(),
                myeloid_share=sub[marker].sum() / m[marker].sum() if m[marker].sum() else None,
            )
        )
sub = save(data, "subtypes")
print(
    sub[sub.gene.isin(G["Local"])]
    .pivot(index="cell", columns="gene", values="myeloid_share")
    .round(3)
)
for place, matrix in [("L", mm), ("B", bb)]:
    for cell in ["MonoMac", "T", "Total"]:
        for marker in G:
            df[place + "_" + cell + "_" + marker] = mean(matrix[cell], marker)
df.to_pickle(D / "data/values.pkl")


def fit(y, x, cov, family):
    w = df[[y, x, *cov]].astype(float)
    w = (w - w.mean()) / w.std(ddof=0)
    model = sm.OLS(w[y], sm.add_constant(w[[x, *cov]])).fit(cov_type="HC3", use_t=True)
    lo, hi = model.conf_int().loc[x]
    test.append(
        dict(
            family=family,
            predictor=x,
            outcome=y,
            adjusted_for="|".join(cov),
            n=len(w),
            beta=model.params[x],
            lo=lo,
            hi=hi,
            p=model.pvalues[x],
        )
    )


test = []
for g in ["S100", "C1Q", "Lipid", "Early", "IFN", "Matrix"]:
    k = "L_MonoMac_" + g
    fit(k, "l", ["b", "B_MonoMac_" + g, "MonoMac_share"], "Myeloid programs")
    fit(k, "inflamed", ["B_MonoMac_" + g, "MonoMac_share"], "Inflammation")
    fit(
        "L_T_Effector",
        k,
        ["T_share", "MonoMac_share", "B_T_Effector", "B_MonoMac_" + g],
        "Effector",
    )
for c in ["MonoMac.05", "MonoMac.13", "MonoMac.15", "MonoMac.08", "MonoMac.07"]:
    fit(c, "l", ["b", "MonoMac_share"], "Subtypes")
    fit(c, "inflamed", ["MonoMac_share"], "Subtype inflammation")
    fit("L_T_Effector", c, ["T_share", "MonoMac_share", "B_T_Effector"], "Subtype effector")
for g in ["L_T_Effector", "L_T_IFN", "T_share", "MonoMac_share"]:
    fit(g, "inflamed", [], "Annotation")
outtest = save(test, "effects")
print(outtest[outtest.q < 0.1].round(4).to_string(index=False))
# A second exact split, conditional on the myeloid expression factor.
# Follow the observed straight line in myeloid CPM for each donor pair.
ids_sub = sorted(v for v in mm if v.startswith("MonoMac."))
assert np.allclose(sum(mm[k].dn for k in ids_sub), m.dn)
assert np.allclose(sum(mm[k].depth for k in ids_sub), m.depth)
cm = cpm(m)[G["Local"]].values
cs = np.array([cpm(mm[k])[G["Local"]].values for k in ids_sub])
w = np.array([mm[k].depth.values / m.depth.values for k in ids_sub])
cnt = np.array([mm[k].dn.values for k in ids_sub])
slope = np.zeros((n, n, 4))
dC = cm[:, None, :] - cm[None, :, :]
for k in range(16):
    if k & 4:
        continue
    z = k.bit_count()
    res0 = F[k]
    res1 = F[k + 4]
    fi = q.to_numpy()[:, None, None] if k & 1 else q.to_numpy()[None, :, None]
    ratio = f.to_numpy()[:, None, None] if k & 2 else f.to_numpy()[None, :, None]
    frac = fi * ratio / (1 - fi + fi * ratio)
    v = np.divide(
        res1 - res0,
        dC,
        out=np.zeros_like(dC) + frac / (np.log(2) * std * scale * 2 ** (res0 * std * scale + mu)),
        where=abs(dC) > 1.0e-9,
    )
    slope += v / (4 * math.comb(3, z))
assert np.allclose(slope * dC, con[:, :, 2, :])
a0 = cs[:, :, None, :]
b0 = cs[:, None, :, :]
A0 = np.where(np.isnan(a0), np.nan_to_num(b0), a0)
B0 = np.where(np.isnan(b0), np.nan_to_num(a0), b0)
s1 = w[:, :, None, None]
s2 = w[:, None, :, None]
mix = (s1 - s2) * (A0 + B0) * 0.5 * slope
state = (s1 + s2) * (A0 - B0) * 0.5 * slope
assert np.allclose((mix + state).sum(0), con[:, :, 2, :])
both = (cnt[:, :, None, None] >= 20) & (cnt[:, None, :, None] >= 20)
ab = (cnt[:, :, None, None] > 0) & (cnt[:, None, :, None] > 0)
assert np.allclose(np.where(~ab, state, 0), 0)
# Separate contributions from within-subtype changes even when one donor has sparse coverage.
comp = np.stack(
    [mix.sum(0), np.where(both, state, 0).sum(0), np.where(~both, state, 0).sum(0)], axis=2
)
assert np.allclose(comp.sum(2), con[:, :, 2])
savecomp = []
details = []
for title, aa, bb0 in [
    ("Blood low", h, a),
    ("Inflammation", hi, ~hi),
    ("All high", df.high.values, ~df.high.values),
]:
    ia = np.where(aa)[0]
    ib = np.where(bb0)[0]
    h0 = comp[ia][:, ib]
    rolls = 10000
    wa = rng.multinomial(len(ia), np.full(len(ia), 1 / len(ia)), rolls) / len(ia)
    wb = rng.multinomial(len(ib), np.full(len(ib), 1 / len(ib)), rolls) / len(ib)
    bs = np.einsum("za,abkg,zb->zkg", wa, h0, wb, optimize=True)
    for j, gene in enumerate(G["Local"] + ["Composite"]):
        raw = h0[:, :, :, j] if j < 4 else h0.mean(-1)
        bsr = bs[:, :, j] if j < 4 else bs.mean(-1)
        av = raw.mean((0, 1))
        for k, lab in enumerate(["Subtype mixture", "Within subtype", "Sparse subtype"]):
            lo, up = np.quantile(bsr[:, k], [0.025, 0.975])
            savecomp.append(
                dict(
                    comparison=title,
                    component=lab,
                    gene=gene,
                    n1=len(ia),
                    n0=len(ib),
                    difference=av[k],
                    lo=lo,
                    hi=up,
                )
            )
    for j, k in enumerate(ids_sub):
        details.append(
            dict(
                comparison=title,
                cluster=k,
                mixture=mix[j][ia][:, ib].mean(),
                state=state[j][ia][:, ib].mean(),
                n1_covered=(cnt[j, ia] >= 20).sum(),
                n0_covered=(cnt[j, ib] >= 20).sum(),
            )
        )
r = save(savecomp, "fine")
print(r.query("comparison=='Blood low'").round(3).to_string(index=False))
r = save(details, "cluster")
print(r.query("comparison=='Blood low'").round(3).to_string(index=False))
within = []
for c in ["MonoMac.05", "MonoMac.13"]:
    for panel in ["S100", "Early", "C1Q", "IFN", "Lipid"]:
        vals = mean(mm[c], panel)
        tab = pd.DataFrame(
            dict(
                y=vals,
                x=df.l,
                b=df.b,
                share=df.MonoMac_share,
                peripheral=df["B_MonoMac_" + panel],
                depth=np.log(mm[c].depth),
            )
        )
        tab = tab[mm[c].dn >= 20]
        tab = (tab - tab.mean()) / tab.std(ddof=0)
        u = sm.OLS(tab.y, sm.add_constant(tab.drop(columns="y"))).fit(cov_type="HC3", use_t=True)
        intervals = u.conf_int().loc["x"]
        within.append(
            dict(
                family="Within",
                cluster=c,
                panel=panel,
                n=len(tab),
                beta=u.params.x,
                lo=intervals.iloc[0],
                hi=intervals.iloc[1],
                p=u.pvalues.x,
            )
        )
print(save(within, "within").round(4).to_string(index=False))
np.savez_compressed(
    D / "data/within.npz", mixture=mix, within=state, stable=both, clusters=np.asarray(ids_sub)
)
# Secondary descriptive statistics in the independently annotated ileal strata.
proc = []
for col in [
    "l",
    "b",
    "MonoMac_share",
    "T_share",
    "L_MonoMac_IFN",
    "L_MonoMac_S100",
    "L_MonoMac_Early",
    "L_MonoMac_C1Q",
]:
    v1, v0 = df.loc[hi, col], df.loc[~hi, col]
    result = stats.ttest_ind(v1, v0, equal_var=False)
    ci = result.confidence_interval()
    proc.append(
        dict(
            family="Ileal annotation",
            feature=col,
            n1=len(v1),
            n0=len(v0),
            mean1=v1.mean(),
            mean0=v0.mean(),
            delta=v1.mean() - v0.mean(),
            lo=ci.low,
            hi=ci.high,
            p=result.pvalue,
        )
    )
print(save(proc, "annotation").round(3))
z = save(pd.read_table(A / "paired/public/effects.tsv").query("study=='IBDverse CD'"), "cd_effects")
