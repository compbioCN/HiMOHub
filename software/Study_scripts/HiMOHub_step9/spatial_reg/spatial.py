from support import *
import statsmodels.api as sm
from scipy.spatial import cKDTree
from scipy.optimize import nnls
from sklearn.cluster import KMeans

rng = np.random.default_rng(20261220)
features = ["C1QB", "C1QC", "FCER1G", "TYROBP", "LAPTM5"]
types = [
    "Podocyte",
    "Parietal",
    "Mesangial",
    "Endothelial",
    "Myeloid",
    "Lymphoid",
    "Stromal",
    "Tubular",
    "Other",
]
c = pd.read_pickle(D / "renal_cells.pkl.gz")
c["batch"] = c.batch.astype(int)
c["myeloid"] = c.type.eq("Myeloid")
x = sparse.load_npz(D / "renal_matrix.npz").astype(float)
gn = load("renal_features").gene
v = c.query("region=='Glom'").copy()
t = (
    c.groupby(["unit", "group", "batch", "region"])
    .agg(
        cells=("type", "size"),
        myeloid=("myeloid", "mean"),
        umi=("umi", "sum"),
        **{g: (g, "sum") for g in features},
    )
    .reset_index()
)
for g in features:
    t[g] = np.log2((0.5 + t[g]) * 1e5 / t.umi)
save(t, "kidney_units")


def linmodel(z, suffix):
    data = []
    for variable in features + ["myeloid"]:
        wide = z.pivot(index=["unit", "group", "batch"], columns="region", values=variable)
        mix = z.pivot(index=["unit", "group", "batch"], columns="region", values="myeloid")
        for region in ["Glom", "Peri", "Other", "Interaction"]:
            v = wide[region] if region != "Interaction" else wide.Glom - wide.Peri
            frac = mix[region] if region != "Interaction" else mix.Glom - mix.Peri
            for adj in [False, True]:
                if adj and variable == "myeloid":
                    continue
                w = pd.DataFrame(
                    dict(
                        x=v,
                        ln=v.index.get_level_values("group") == "SLE",
                        mb=frac,
                        batch=v.index.get_level_values("batch"),
                    )
                ).dropna()
                vars = (
                    ["ln"] + (["batch"] if w.batch.nunique() > 1 else []) + (["mb"] if adj else [])
                )
                fit = sm.OLS(w.x, sm.add_constant(w[vars].astype(float))).fit(
                    cov_type="HC3", use_t=True
                )
                data.append(
                    [
                        suffix,
                        region,
                        variable,
                        int(adj),
                        sum(w.ln),
                        sum(~w.ln),
                        fit.params["ln"],
                        *fit.conf_int().loc["ln"],
                        fit.pvalues["ln"],
                    ]
                )
    return data


valid = t[(t.cells >= 50) & (t.umi >= 1000)]
out = pd.DataFrame(
    linmodel(valid, "All") + linmodel(valid[valid.batch == 0], "Batch 0"),
    columns="stratum region feature adjust_for_fraction n1 n0 beta lo hi p".split(),
)
out["q"] = st.false_discovery_control(out.p)
save(out, "kidney_effects")
print(out.query('stratum=="All" and region in ["Glom","Interaction"]'))
# Patient-held-out pseudospots of 30 cells assigned without using their expression.
PIDs = c.unit.unique()
runs = []
vals = []
sums = {}
ncts = {}
C = c[c.region.isin(["Glom", "Peri"])].copy()
C["ctype"] = pd.Categorical(C.type, categories=types).codes
for pid, sub in C.groupby("unit"):
    mat = sparse.csr_matrix(
        (np.ones(len(sub)), (sub.ctype, np.arange(len(sub)))), shape=(len(types), len(sub))
    )
    sums[pid] = (mat @ x[sub.index]).toarray()
    ncts[pid] = mat.sum(1).A1
for pid, sub in C.groupby("unit"):
    refs = (sum(sums.values()) - sums[pid]) / (sum(ncts.values()) - ncts[pid])[:, None]
    assert np.isfinite(refs).all()
    wt = np.maximum(refs.mean(0), 0.01) ** -0.5
    for (slide, bio), ss in sub.groupby(["slide", "biopsy"]):
        if len(ss) < 60:
            continue
        pos = ss[["x", "y"]].values
        centers = rng.choice(len(ss), min(60, len(ss) // 30), replace=False)
        dist, idx = cKDTree(pos).query(pos[centers], 30)
        for ith in np.where(dist[:, -1] < 100)[0]:
            cells = ss.index.values[idx[ith]]
            truth = np.bincount(C.loc[cells, "ctype"], minlength=len(types)) / 30
            y = x[cells].sum(0).A1
            for method, wt0 in [
                ("NNLS", wt),
                ("Unweighted", np.ones_like(wt)),
                ("Masked", wt * (~gn.isin(features)).values),
            ]:
                pred = nnls((refs * wt0).T, y * wt0)[0]
                pred /= pred.sum()
                for i, k in enumerate(types):
                    runs.append([pid, bio, ith, method, k, truth[i], pred[i]])
pse = pd.DataFrame(runs, columns="unit biopsy spot method type observed predicted".split())
pse["ae"] = abs(pse.predicted - pse.observed)
save(pse, "pseudospots")
r = pse.groupby(["unit", "type", "method"]).ae.mean().reset_index()
save(r, "mapping_mae")
print(r.groupby(["type", "method"]).ae.median())
# Neighborhoods: composition clusters derived from 16 other cells in the same glomerulus.
a = []
neighbors = []
for k, h in v.groupby(["unit", "slide", "biopsy", "glom"]):
    if len(h) < 33:
        continue
    pos = h[["x", "y"]].values
    dist, idx = cKDTree(pos).query(pos, 33)
    assert np.all(idx[:, 0] == np.arange(len(h)))
    keep = dist[:, 16] < 100
    cot = pd.Categorical(h.type, categories=types).codes
    a.append(
        pd.DataFrame(
            np.eye(len(types))[cot[idx[:, 1:17]]].mean(1)[keep], columns=types, index=h.index[keep]
        )
    )
    # Permutation within glomeruli preserves compartment, sample and anatomical cell positions.
    neighbors.append((k[0], h.group.iloc[0], cot, idx[:, 1:]))
a = pd.concat(a).sort_index()
w = v.loc[a.index].groupby("unit").unit.transform("size")
clu = KMeans(n_clusters=5, n_init=25, random_state=812).fit(a, sample_weight=1 / w)
sub = v.loc[a.index].copy()
sub["niche"] = clu.labels_
prof = a.groupby(clu.labels_).mean()
print(prof.to_string())
save(prof.reset_index(names="niche"), "niche_centers")
nt = sub.groupby(["unit", "group", "niche"]).size().unstack("niche", fill_value=0)
save(nt.div(nt.sum(1), axis=0).reset_index(), "niche_fractions")
sub["C1Q"] = sub.C1QB + sub.C1QC
save(
    sub.groupby(["unit", "group", "niche"])
    .agg(cells=("type", "size"), C1Q=("C1Q", "sum"), umi=("umi", "sum"), myeloid=("myeloid", "sum"))
    .reset_index(),
    "niche_activity",
)
# Largest qualifying glomerulus among LN biopsies.
peak = sub.groupby(["group", "unit", "slide", "biopsy", "glom"]).size().loc["SLE"].idxmax()
key = sub[
    (sub.unit == peak[0])
    & (sub.glom == peak[-1])
    & (sub.slide == peak[1])
    & (sub.biopsy == peak[2])
]
center = key[["x", "y"]].mean()
half = np.ceil(np.max(abs(key[["x", "y"]].values - center.values)) / 10) * 10 + 30
show = c[
    (c.unit == peak[0])
    & (c.slide == peak[1])
    & (c.biopsy == peak[2])
    & (abs(c.x - center.x) <= half)
    & (abs(c.y - center.y) <= half)
].copy()
show["x"] -= center.x
show["y"] -= center.y
show["radius"] = half
show["niche"] = sub.niche.reindex(show.index)
show["target"] = show.index.isin(key.index)
save(show, "glomerulus_roi")


# Local homotypic enrichment. Compare label permutations conditional on kNN adjacency, and a finer local-block sensitivity.
def calcnull(block, B):
    res = {}
    for pid, group, cot, idx in neighbors:
        M = cot == types.index("Myeloid")
        value = np.repeat(M[None, :], B + 1, axis=0)
        # For the density check restrict exchanges using local graph indegree.
        if block:
            # Density matched null uses indegree in the directed 8-neighbor graph.
            dens = np.bincount(idx[:, :8].ravel(), minlength=len(M))
            bins = np.digitize(dens, [6, 10])
        else:
            bins = np.zeros(len(M))
        for it in np.unique(bins):
            subset = np.flatnonzero(bins == it)
            value[1:, subset] = rng.permuted(value[1:, subset], axis=1)
        h, i = np.where(value)
        same = value[h[:, None], idx[i, :]]
        for kk in [4, 8, 16, 32]:
            vals = np.bincount(h, weights=same[:, :kk].sum(1) / kk, minlength=B + 1)
            state = res.setdefault((pid, group, kk), [0, np.zeros(B + 1)])
            state[0] += M.sum()
            state[1] += vals
    stats = []
    prom = []
    for (pid, group, k), (n, x) in res.items():
        if n < 10:
            continue
        x /= n
        stats.append(
            [
                pid,
                group,
                k,
                n,
                block,
                x[0],
                x[1:].mean(),
                x[0] - x[1:].mean(),
                (1 + sum(x[1:] >= x[0])) / (B + 1),
            ]
        )
        prom.extend([[pid, group, k, block, i, x[i]] for i in range(B + 1)])
    return stats, prom


a1, p1 = calcnull(0, 499)
a2, p2 = calcnull(1, 499)
r = pd.DataFrame(
    a1 + a2, columns="unit group k n_myeloid density_matched observed expected excess p".split()
)
r["q"] = st.false_discovery_control(r.p)
save(r, "neighbor_tests")
save(
    pd.DataFrame(p1 + p2, columns="unit group k density_matched iter frequency".split()),
    "neighbor_null",
)
print(r.groupby(["group", "density_matched", "k"]).excess.agg(["median", "count"]))
