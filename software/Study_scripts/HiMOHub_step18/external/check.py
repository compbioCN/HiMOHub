"""Independent source audit and paired lineage tests."""

from pathlib import Path
import pandas as pd, numpy as np, statsmodels.api as sm
from scipy import stats as st
from itertools import combinations

D = Path(__file__).resolve().parent
R = D.parents[1]
Q = D / "public"
O = D / "data"
u = pd.read_table(R / "HiMOHub_step14/perstudy/units.tsv")
h = pd.read_pickle(O / "design.pkl")
atlas = R / "HiMOHub_step8"
r = np.load(atlas / "release/analysis_rows.npy", mmap_mode="r")
ref = u[u.id.isin([10, 18]) | u.unit.isin(h.unit)]
assert ref[ref.id.isin([10, 18])].block.nunique() == 1
assert ref.block.nunique() == 3
seen = {}
rows = []
for ib, g in ref.groupby("block"):
    hashes = []
    for t in g.itertuples():
        p = atlas / "core/units" / t.unit
        ix = np.load(p / "final.npy")[r[t.a : t.b] - t.start]
        hashes.append(np.load(p / "hash.npy", mmap_mode="r")[ix, :2])
        assert len(ix) == t.keep
    lab = "IBDverse" if g.id.iloc[0] in [10, 18] else g.project.iloc[0][4:]
    seen[lab] = (
        set(g.file_id),
        np.unique(np.concatenate(hashes)[:, 0]),
        np.unique(np.concatenate(hashes)[:, 1]),
        int(g.keep.sum()),
    )
for a, b in combinations(seen, 2):
    k, j = seen[a], seen[b]
    rows.append(
        dict(
            first=a,
            second=b,
            n1=k[3],
            n2=j[3],
            shared_files=len(k[0] & j[0]),
            same_full_profile=len(np.intersect1d(k[1], j[1])),
            same_common_profile=len(np.intersect1d(k[2], j[2])),
        )
    )


def save(a, name):
    print(a.round(5).to_string(index=False))
    a.to_csv(Q / f"{name}.tsv", sep="\t", index=False, float_format="%.10g")


save(pd.DataFrame(rows), "overlap")
v = (
    h.groupby(["project", "region"])
    .agg(
        patients=("patient", "nunique"),
        specimens=("gsm", "nunique"),
        sites=("site", lambda z: "|".join(sorted(set(z)))),
        source=("block", "first"),
    )
    .reset_index()
)
for j, z in v.iterrows():
    subset = h[h.project == z.project]
    groups = subset.groupby("region").patient.agg(set)
    v.loc[j, "both_sites"] = len(set.intersection(*groups))
    v.loc[j, "patients_project"] = subset.patient.nunique()
save(v, "coverage")
p = pd.read_pickle(O / "raw.pkl")
p["female"] = p.female.astype(float)
p["age"] = p.age.astype(float)
genes = ["KSR1", "JAK2", "CXCL9", "CXCL10", "S100A12", "CXCL8"]
d = (
    p.groupby(["project", "patient", "region", "lineage"])
    .agg({**dict.fromkeys(["dn", "depth"] + genes, "sum"), "age": "first", "female": "first"})
    .reset_index()
)
d = d[(d.dn >= 20) & (d.depth >= 10000)]


def cpm(t):
    return np.log2(1 + 1e6 * t[genes].div(t.depth, axis=0))


def z(x):
    return (x - x.mean()) / x.std(ddof=0)


def score(t):
    return z(z(cpm(t)[genes[2:]]).mean(1))


designs = []
for (project, region), g in d.groupby(["project", "region"]):
    gr = {k: y.set_index("patient") for k, y in g.groupby("lineage")}
    a = gr["Total"]
    for gene, alt, opp in [("KSR1", "MonoMac", "Epithelial"), ("JAK2", "Epithelial", "MonoMac")]:
        x, y = gr[alt], gr[opp]
        idx = x.index.intersection(y.index)
        design = pd.DataFrame(
            dict(
                response=cpm(x)[gene] - cpm(y)[gene],
                marker=score(a),
                age=a.age,
                sex=a.female,
                dep=np.log(x.depth),
                dep2=np.log(y.depth),
                frac=x.dn / a.dn,
                frac2=y.dn / a.dn,
            )
        ).loc[idx]
        assert design.drop(columns="sex").notna().all().all()
        designs.append(
            z(design)
            .fillna(0)
            .assign(project=project, site=region, test="Lineage difference", gene=gene)
        )
        rest = a.loc[x.index, genes + ["depth"]] - x[genes + ["depth"]]
        assert rest.min().min() >= 0
        design = pd.DataFrame(
            dict(
                response=cpm(x)[gene],
                marker=score(rest),
                age=x.age,
                sex=x.female,
                dep=np.log(x.depth),
                frac=x.dn / a.dn,
            )
        ).loc[x.index]
        designs.append(
            z(design)
            .fillna(0)
            .assign(project=project, site=region, test="Other cells only", gene=gene)
        )
out = []
for (site, gene, test), g in pd.concat(designs).groupby(["site", "gene", "test"]):
    X = (
        g.drop(columns=["response", "project", "site", "gene", "test"])
        .fillna(0)
        .assign(cohort=g.project.eq("GSE282122").astype(float))
    )
    X = sm.add_constant(X.loc[:, X.std() > 1e-8])
    assert np.linalg.matrix_rank(X) == X.shape[1]
    m = sm.OLS(g.response, X).fit(cov_type="HC3", use_t=True)
    iv = m.conf_int().loc["marker"]
    out.append(
        dict(
            site=site,
            gene=gene,
            test=test,
            n=len(g),
            beta=m.params.marker,
            lo=iv.iloc[0],
            hi=iv.iloc[1],
            p=m.pvalues.marker,
        )
    )
d = pd.DataFrame(out)
d["q"] = d.groupby("test").p.transform(st.false_discovery_control)
save(d, "specificity")
