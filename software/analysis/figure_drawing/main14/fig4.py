from base import *
from scipy.cluster.hierarchy import leaves_list, linkage
from scipy.spatial.distance import squareform

q = WorkbookData(4)


def read(panel, title, key, desc, df=None):
    q.raw(panel, title, g, key, desc, df)


tree = get(g, "tree")
pairs = get(g, "pairs")
coh = get(g, "cohorts").drop(columns=["donor_field"])
model = get(g, "comparison")
pr = get(g, "projection")
wh = get(g, "withheld")
pkl = b / "endotypes28/private/tree.pkl"
f, br, rho, bc, L, M = pd.read_pickle(pkl)
assert len(f) == 31 and len(br) == 5
eq(linkage(squareform(1 - M, checks=False), method="average", optimal_ordering=True), L)
names = tree.set_index("signature").program
order = leaves_list(L)
labels = [names[f[i]] for i in order]
assert labels == tree[tree.clustered].sort_values("leaf").program.to_list()
assert (
    tree[tree.clustered].exclusive.sum() == 391 and tree[tree.branch.notna()].exclusive.sum() == 292
)
assert set(coh.query('split=="Learning"').diagnosis).isdisjoint(
    set(coh.query('split!="Learning"').diagnosis)
)
assert len(pairs[pairs.split != "Learning"]) == 930
bh(pairs)
H = pd.DataFrame(M, index=[names[z] for z in f], columns=[names[z] for z in f]).loc[labels, labels]
K = pd.DataFrame(np.nan, index=labels, columns=labels)
over = []
idx = {names[v]: j for j, v in enumerate(f)}
for split, h in coh.groupby("split"):
    D = {
        dx: np.nanmean(np.stack([rho[proj] for proj in sub.project]), axis=0)
        for dx, sub in h.groupby("diagnosis")
    }
    for _, z in pairs[pairs.split == split].iterrows():
        i = idx[z.left]
        j = idx[z.right]
        vv = [(dx, mat[i, j]) for dx, mat in D.items() if np.isfinite(mat[i, j])]
        over.extend([(split, dx, z.left, z.right, r0) for dx, r0 in vv])
        vals = [v for _, v in vv]
        assert len(vals) == z.diseases
        if split != "Learning":
            ttest(vals, z, "rho")
        else:
            eq(H.at[z.left, z.right], z.rho)
        if split == "Donors":
            K.loc[z.left, z.right] = K.loc[z.right, z.left] = z.rho
mixed = H.copy()
tr = np.tril_indices(len(labels), -1)
mixed.values[tr] = K.values[tr]
np.fill_diagonal(mixed.values, np.nan)
mixed.index.name = "program"
read(
    "A",
    "A | Triangles",
    "pairs",
    "Upper triangle, learning. Lower triangle, held-out donor studies. Color range ±0.75. Values here are unclipped. Diagonal colors indicate branch membership.",
    mixed.reset_index(),
)
read(
    "A",
    "A | Programs",
    "tree",
    "All 85 original programs. After removing genes shared between programs, 31 programs entered the hierarchy. leaf gives the display order. The five named branches include 23 programs.",
)
link = pd.DataFrame(L, columns=["left", "right", "distance", "leaf_count"])
link.insert(0, "node", range(len(f), 2 * len(f) - 1))
nodes = pd.DataFrame({"node": range(len(f)), "program": [names[i] for i in f]})
q.add(
    "A",
    "A | Tree nodes",
    nodes,
    pkl,
    "Leaf identifier and label for A | Linkage. The hierarchy was learned on 41 studies of 14 diseases.",
)
q.add(
    "A",
    "A | Linkage",
    link,
    pkl,
    "Average linkage on one minus the learning-set mean Spearman correlation. Node numbers refer to A | Tree nodes or earlier rows here. Cut distance 0.8.",
)
read(
    "A",
    "A | Pairwise tests",
    "pairs",
    "Means and 95% t intervals across diseases. Learning estimates are descriptive. BH jointly over 465 pairs in each of two test strata. Stability is co-clustering frequency in 1,000 learning disease resamples.",
)
q.add(
    "A",
    "A | Disease correlations",
    pd.DataFrame(over, columns=["split", "diagnosis", "left", "right", "rho"]),
    pkl,
    "Mean within-study Spearman correlation per disease and program pair, over available sources. Inputs for A | Pairwise tests.",
)
read(
    "A, B",
    "AB | Studies",
    "cohorts",
    "n is the number of case observations per source. Donors and Samples are distinct strata. Only Donors appear as test data in the figure. Counts are study specific.",
    coh,
)
read(
    "A, B",
    "AB | Score coverage",
    "assays",
    "By study and program. A score requires at least four and at least two-thirds of the nonoverlapping genes to be available and variable.",
)
h = wh.groupby(["split", "project", "diagnosis", "model", "n"], as_index=False).agg(
    value=("r2", "mean"), targets=("omitted", "size")
)
disease = h.groupby(["split", "diagnosis", "model"], as_index=False).agg(
    value=("value", "mean"), sources=("project", "size"), observations=("n", "sum")
)
pcols = ["split", "diagnosis", "model"]
eq(
    disease.sort_values(pcols)[["value", "sources", "observations"]],
    pr.sort_values(pcols)[["value", "sources", "observations"]],
)
tt = (
    pr[pr.split == "Donors"]
    .pivot(index="diagnosis", columns="model", values="value")
    .sort_values("Continuous", ascending=False)
)
assert len(tt) == 10 and wh.train_diseases.nunique() == 1 and wh.train_diseases.min() == 13
assert set(wh.train_sources).issubset({31, 32, 33})
for _, v in model.groupby(model.model.isin(["First PC", "Same branch"])):
    bh(v)
for _, z in model.iterrows():
    e = pr[(pr.split == z.split) & (pr.model == z.model)]
    assert e.sources.sum() == z.sources and e.observations.sum() == z.n and len(e) == z.diseases
    eq(e.value.mean(), z.r2)
    ttest(e.value if z.model == "Continuous" else e.difference, z, "gain")
read(
    "B",
    "B | Displayed models",
    "projection",
    "Six k-means groups, first principal component and continuous five-axis regression. Row order follows the five-axis estimate. Lines span the three displayed values.",
    tt[["6 groups", "First PC", "Continuous"]].reset_index(),
)
read(
    "B",
    "B | Target estimates",
    "withheld",
    "One minus mean squared error for each omitted target, source and model. Within a model, repeated targets refer to the same source. Training numbers refer to the sources eligible for that omission.",
)
read(
    "B",
    "B | Model parameters",
    "models",
    "groups 0, −1 and −2 are the five-axis, PC1 and own-axis regression coefficients. For positive group counts, columns give cluster centroids and associated predictions.",
)
read(
    "B, C",
    "BC | Disease estimates",
    "projection",
    "Averages across omitted targets within source and then across sources within disease. Difference = five-axis score minus model value, paired within disease.",
)
model["family"] = np.where(
    model.model.isin(["First PC", "Same branch"]), "Secondary (4 tests)", "Primary (12 tests)"
)
read(
    "C",
    "C | Paired gains",
    "comparison",
    "Mean gain and 95% t interval across diseases. Continuous rows compare against zero. Other rows compare the five-axis model against the named alternative. BH families include both holdout strata.",
    model,
)


def audit(panel, scope, test, n, p, source, note):
    q.check(
        panel,
        scope,
        test,
        n,
        p,
        "response_endotypes/endotypes28/public/Gradient28_" + source + ".tsv",
        note,
    )


audit(
    "A",
    "Bulk program correlations",
    "Spearman correlations, averaged first within and then across diseases. Held-out disease-level two-sided t tests and 95% t intervals.",
    "41 sources, 14 learning diseases. 17 donor sources, 11 different diseases, 1,521 donor records. Per pair, 10–11 held-out diseases.",
    "No P for the tree. Exact pairwise P and q in A | Pairwise tests. BH across 930 tests.",
    "pairs",
    "31 programs, 391 exclusive genes. Cut at 0.8, retaining five branches with ≥3 programs.",
)
audit(
    "B",
    "Expression reconstruction",
    "Descriptive estimates per disease. Displayed connectors span model estimates, not uncertainty.",
    "23 targets, 31–33 training sources across 13 diseases. Holdout 1,489 donor records from 16 sources, 10 diseases.",
    "No test per disease. Pooled comparisons in C.",
    "projection",
    "The 14-disease learning hierarchy was fixed before fitting projection models on the eligible subset.",
)
audit(
    "C",
    "Means and paired model gains",
    "Two-sided paired t tests by disease, 95% t intervals. BH across 12 primary or 4 secondary tests.",
    "10 held-out diseases. Nine sample-based diseases entered the parallel correction only.",
    "Five axes versus PC1, P = 0.006226708026, q = 0.006226708026. Versus own axis, P = 8.881449116e−05, q = 0.0001776289823.",
    "comparison",
    "Full set of seven plotted comparisons in C | Paired gains. This evaluates reconstruction of expression.",
)
q.write()
