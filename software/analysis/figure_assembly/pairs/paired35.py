"""Matched RNA and serum panels. Run in the HiMOHub tree. Aggregate outputs only."""

from pathlib import Path
import numpy as np, pandas as pd, statsmodels.api as sm
import argparse
from scipy.stats import false_discovery_control

here = Path(__file__).resolve().parent
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument(
    "root",
    type=Path,
    nargs="?",
    default=here.parents[1],
    help="Root of the working study tree containing trusted local data products",
)
parser.add_argument(
    "--output", type=Path, default=here, help="Destination for the two summary tables"
)
args = parser.parse_args()
root = args.root.resolve()
outdir = args.output.resolve()
outdir.mkdir(parents=True, exist_ok=True)
# The cellular landscape phenotype input script was identical to tissue niches.
phenotype = Path("phenotype/private/IBD.pkl")
ibd = root / "cellular_landscape" / phenotype
if not ibd.exists():
    ibd = root / "tissue_niches" / phenotype
m, x, _ = pd.read_pickle(root / "cell_origin/multi22/private/gut.pkl")
a, y = pd.read_pickle(ibd)
gene_file = Path("clinical_and_agent_studies/biology29/public/Inflammation29_genes.tsv")
genes = pd.read_table(
    root / gene_file
    if (root / gene_file).exists()
    else here.parents[2] / "Cross_tissue_analysis" / gene_file
)


def z(v):
    return (v - v.mean()) / v.std(ddof=0)


assert m.index.equals(x.index) and a.index.equals(y.index) and a.sample_id.is_unique
m = m.loc[m.dx.isin(["CD", "UC"]) & m.blood].copy()
assert m.sample_id.is_unique and m.sample_id.isin(a.sample_id).all()
y = y.set_axis(a.sample_id, axis=0).loc[m.sample_id].set_axis(m.index, axis=0)
for gene in set(x) & set(y) & set(genes.gene):
    np.testing.assert_allclose(x.loc[m.index, gene], y[gene])
m["active"] = m.h.gt(0).astype(float)
m["uc"] = m.dx.eq("UC").astype(float)
wt = ["age", "female", "Berlin", "uc", "ileal", "active"]
m = m.join(pd.get_dummies(m.batch, prefix="batch", drop_first=True, dtype=float))
wt += list(m.filter(regex="^batch_").columns)
m["date"] = pd.to_datetime(m.visit)
pr = {"IFN": ["CXCL9", "CXCL10"], "S100": ["EN-RAGE", "IL8"]}
avoid = ["CXCL9", "CXCL10", "S100A12", "CXCL8"]
rn = {k: [g for g in genes.loc[genes.program == k, "gene"] if g not in avoid] for k in pr}
assert len(rn["IFN"]) == 27 and len(rn["S100"]) == 26 and not set(rn["IFN"]) & set(rn["S100"])
assert not y[sum(rn.values(), [])].isna().any().any()
assert not m[wt + sum(pr.values(), [])].isna().any().any()
assert m.groupby(["pid", "visit"])[sum(pr.values(), [])].nunique().max().max() == 1
assert m.pid.nunique() == 156 and len(m) == 218


def analyze(d, mode):
    d = d.copy()
    pl = d.drop_duplicates(["pid", "visit"])
    for k in pr:
        d["RNA" + k] = z(z(y.loc[d.index, rn[k]]).mean(axis=1))
        zprot = z(z(pl[pr[k]]).mean(axis=1))
        ref = pl[["pid", "visit"]].assign(score=zprot).set_index(["pid", "visit"]).score
        d["Ser" + k] = ref.reindex(pd.MultiIndex.from_frame(d[["pid", "visit"]])).values
    obs = []
    weights = 1 / d.groupby("pid").pid.transform("size")
    for k in pr:
        cols = ["SerIFN", "SerS100"] + wt
        X = sm.add_constant(d[cols].astype(float))
        for col in list(X.columns)[::-1]:
            if np.linalg.matrix_rank(X) == len(X.columns):
                break
            if col in wt and np.linalg.matrix_rank(X.drop(columns=col)) == np.linalg.matrix_rank(X):
                X = X.drop(columns=col)
        assert np.linalg.matrix_rank(X) == len(X.columns)
        fit = sm.WLS(d["RNA" + k], X, weights=weights).fit(
            cov_type="cluster", cov_kwds={"groups": d.pid}, use_t=True
        )
        for what, sign in [
            ("IFN", [1, 0]),
            ("S100", [0, 1]),
            ("matched minus other", [1, -1] if k == "IFN" else [-1, 1]),
        ]:
            test = fit.t_test([0] + sign + [0] * (X.shape[1] - 3))
            obs.append(
                dict(
                    analysis=mode,
                    RNA=k,
                    serum=what,
                    n_people=d.pid.nunique(),
                    n_visits=len(pl),
                    n_tissue=len(d),
                    estimate=test.effect.item(),
                    lo=test.conf_int()[0, 0],
                    hi=test.conf_int()[0, 1],
                    p=test.pvalue.item(),
                )
            )
    r = pd.DataFrame(obs)
    r["BH_6"] = false_discovery_control(r.p)
    return r


# All eligible IBD sites including discordant sites. Sensitivity uses one site at the first matched visit per participant.
out = pd.concat(
    [
        analyze(m, "All"),
        analyze(
            m.sort_values(["pid", "date", "tissue", "sample_id"]).drop_duplicates("pid"), "First"
        ),
    ]
)
out.to_csv(outdir / "RNA_serum.tsv", sep="\t", index=False)
pd.DataFrame([{"panel": k, "RNA": " ".join(rn[k]), "serum": " ".join(pr[k])} for k in pr]).to_csv(
    outdir / "Panel_genes.tsv", sep="\t", index=False
)
print(out.round(5).to_string(index=False))
