"""Genetically nominated lineages, tissue inflammation and matched peripheral blood."""

from pathlib import Path
import pandas as pd, numpy as np, statsmodels.api as sm
from scipy import stats as st

W = Path(__file__).resolve().parents[1]
R = W.parent
D = W / "regulation"
O = D / "public"
x = pd.read_pickle(D / "input.pkl")
col = pd.read_table(R / "regulatory_evidence/regulatory/strict_replication.tsv")
a, b = "0e5c75_ileum", "5e9d99_ileum"
p = "0e5c75_blood"
u, Y, meta, panels = pd.read_pickle(W / "clinical/input.pkl")
z = lambda v: (v - v.mean()) / v.std(ddof=0)


def local(t):
    return z(z(t[panels["Local"]]).mean(axis=1))


def group(tag, g):
    return x[(x.p == tag) & (x.cluster == g)].set_index("donor")


def model(t):
    t = t.dropna().copy()
    if len(t) < 20 or t.y.std() < 1e-8:
        return {}
    t = t.loc[:, t.std() > 1e-8]
    t = z(t)
    X = sm.add_constant(t.drop(columns="y"))
    if len(t) - X.shape[1] < 10 or np.linalg.matrix_rank(X) < X.shape[1]:
        return {}
    m = sm.OLS(t.y, X).fit(cov_type="HC3", use_t=True)
    lo, hi = m.conf_int().loc["l"]
    return dict(n=len(t), beta=m.params.l, lo=lo, hi=hi, p=m.pvalues.l)


def design(tag, g, gene):
    t = group(tag, g)
    v = group(tag, "Total")
    t = t.loc[t.index.intersection(v.index)]
    return pd.DataFrame(
        dict(
            y=t[gene],
            l=local(v),
            age=t.age_num,
            female=(t.sex == "female") * 1,
            depth=np.log(t.depth),
            fraction=t.dn / v.dn,
        )
    ).loc[t.index]


def save(tab, name):
    tab.to_csv(O / (name + ".tsv"), sep="\t", index=False)


rows = []
pair = []
targets = pd.read_pickle(R / "paired_tissues/paired/local/scores.pkl")[0]["IBDverse CD"]
assert np.allclose(local(group(a, "Total").loc[targets.index]), targets.l, atol=2.0e-6)
for gene, g in zip(col.gene, col.cluster):
    if g == "Fibroblast":
        continue
    for tag in [a, b]:
        t = design(tag, g, gene)
        r = model(t)
        if r:
            rows.append(dict(gene=gene, lineage=g, series="A" if tag == a else "B", **r))
        if tag != a:
            continue
        j = t.index.intersection(targets.index)
        t = t.loc[j].copy()
        t["blood"] = targets.loc[j, "b"]
        t["l"] = targets.loc[j, "l"]
        r = model(t)
        if r:
            rows.append(dict(gene=gene, lineage=g, series="Paired", **r))
        if g in ["B", "T", "MonoMac", "Plasma"]:
            v = group(p, g)
            w = t.copy()
            w["depth_B"] = np.log(v.depth)
            w["fraction_B"] = v.dn / group(p, "Total").dn
            for label, y in [("Ileum", w.y), ("Blood", v[gene]), ("Gap", w.y - v[gene])]:
                h = w.copy()
                h["y"] = y
                r = model(h)
                if r:
                    pair.append(dict(gene=gene, lineage=g, series=label, **r))


def adj(rows):
    t = pd.DataFrame(rows)
    t["q"] = t.groupby("series").p.transform(st.false_discovery_control)
    return t


d = adj(rows)
f = adj(pair)
save(f, "Matched_risk_genes")
save(d, "Mucosal_risk_genes")
j = col[["gene", "cluster", "h4", "context", "gwas_lead", "qtl_lead", "gwas_p"]].rename(
    columns={"cluster": "lineage"}
)
for tag in ["A", "B", "Paired"]:
    u1 = d[d.series == tag].drop(columns="series")
    j = j.merge(
        u1.rename(columns={k: k + "_" + tag for k in ["n", "beta", "lo", "hi", "p", "q"]}),
        on=["gene", "lineage"],
        how="left",
    )
j["joint_p"] = np.where((j.beta_A * j.beta_B) > 0, np.maximum(j.p_A, j.p_B), 1.0)
j["joint_q"] = st.false_discovery_control(j.joint_p)
save(j, "Risk_replication")
print(
    "Joint",
    j.sort_values("joint_q")
    .head(9)[["gene", "lineage", "beta_A", "beta_B", "joint_q", "beta_Paired", "q_Paired"]]
    .round(4)
    .to_string(index=False),
    flush=True,
)
print(
    "pairs",
    f.query("series=='Gap'").sort_values("p").head(6).round(4).to_string(index=False),
    flush=True,
)
G = Y.loc[meta.site_idx].reset_index(drop=True)
tgt = pd.read_pickle(R / "paired_tissues/paired/local/scores.pkl")[0]
res = []
for diag, t in meta.groupby("dx"):
    l = tgt["IBDome " + diag]
    mat = t[["age", "female", "ileal", "resected", "Berlin", "IPSS"]].copy()
    mat["blood"] = l.b
    for g in col.gene.unique():
        if g not in G:
            continue
        for adj_name in ["Serum", "Serum and markers"]:
            m = mat.copy()
            if adj_name != "Serum":
                m[["PTPRC", "CD68", "EPCAM"]] = t[["PTPRC", "CD68", "EPCAM"]]
            m["l"] = G.loc[t.index, g]
            for label, y in [("Pathology", t.pathology), ("Local", l.l)]:
                m["y"] = y
                out = model(m)
                if out:
                    res.append(dict(gene=g, disease=diag, model=adj_name, outcome=label, **out))
z1 = pd.DataFrame(res)
z1["q"] = z1.groupby(["model", "outcome"]).p.transform(st.false_discovery_control)
save(z1, "Clinical_risk_genes")
print(
    "hits",
    z1.query("model=='Serum and markers' and outcome=='Pathology'")
    .sort_values("p")
    .head(7)
    .round(4)
    .to_string(index=False),
)
