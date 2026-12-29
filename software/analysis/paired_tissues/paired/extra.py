"""Matched spatial-program partial correlations in baseline paired cohorts."""

import subprocess, io, pickle
from pathlib import Path
import pandas as pd, numpy as np
from scipy import stats as st, sparse

D = Path(__file__).resolve().parent
R = D.parents[1]
V = R / "multiomics/response"
program = pd.read_table(D.parent / "space/public/genes.tsv")
assert not program.gene.duplicated().any()
G = program.groupby("signal").gene.agg(list).to_dict()
raw = pickle.load(open(R / "regulatory_evidence/paired/inputs.pkl", "rb"))
local = pickle.load(open(D / "local/scores.pkl", "rb"))[0]


# Recover low-abundance epithelial lineage markers excluded from the small legacy gene panel.
def skin(site):
    result = subprocess.check_output(
        [
            "Rscript",
            "--vanilla",
            "-e",
            """
  args=commandArgs(TRUE)
  x=readRDS(args[1])
  map=read.delim(args[2],stringsAsFactors=FALSE)
  ix=which(x$samples$time==0)
  m=match(map$feature,x$feature)
  stopifnot(!anyNA(m))
  h=x$expression[m,ix,drop=FALSE]
  hit=which(map$gene%in%read.delim(args[3])$gene)
  tt=apply(h,2,function(y)100*(rank(y)[hit]-.5)/length(y))
  colnames(tt)=x$samples$subject[ix]
  write.table(data.frame(gene=map$gene[hit],tt,check.names=FALSE),file='',quote=FALSE,row.names=FALSE,sep='\t')
 """,
            str(R / f"discovery_cohort/results/PSO_tx_{site}/normalized.rds"),
            str(V / f"work/A{22 if site == 'blood' else 18}.map.tsv"),
            str(D.parent / "space/public/genes.tsv"),
        ]
    )
    w = pd.read_table(io.BytesIO(result), index_col=0).T
    lock = local["Psoriasis"].index
    assert w.index.is_unique and set(w.index) == set(lock.astype(str))
    return w.loc[lock.astype(str)].set_axis(lock)


def ileum(site):
    k = "0e5c75_" + site
    t = R / "program_discovery/discovery"
    genes = pd.read_table(R / "reference_atlas/core/genes.tsv").gene.values[
        np.load(t / f"counts/{k}.genes.npy")
    ]
    u = pd.read_table(
        t / "units.tsv.gz",
        dtype=str,
        keep_default_na=False,
        usecols=["p", "cluster", "id", "donor", "depth"],
    )
    g = u[(u.p == k) & (u.cluster == "Total")].set_index("donor").loc[local["IBDverse CD"].index]
    assert g.index.is_unique
    c = sparse.load_npz(t / f"counts/{k}.npz")[g.id.astype(int).values]
    assert np.array_equal(c.sum(1).A1, g.depth.astype(int).values)
    m = pd.Index(genes).intersection(program.gene)
    a = c[:, pd.Index(genes).get_indexer(m)].toarray()
    return pd.DataFrame(np.log2(1 + 1e6 * a / c.sum(1).A1[:, None]), columns=m, index=g.index)


pairs = {
    "Psoriasis": (skin("blood"), skin("skin")),
    "Stable COPD": raw["148877", "D-07"],
    "Acute COPD": raw["148871", "SCREENING"],
    "IBDverse CD": (ileum("blood"), ileum("ileum")),
}
rng = np.random.default_rng(21718)
rows = []


def partial(a, w):
    z = st.zscore(a, axis=0)
    X = np.c_[np.ones(len(z)), z[:, :4]]
    Y = z[:, 4:]
    # A row of w is a bootstrap multiplicity vector. Refit regressions after each draw.
    xx = (w @ np.einsum("ni,nj->nij", X, X).reshape(len(X), -1)).reshape(-1, 5, 5)
    xy = (w @ np.einsum("ni,nj->nij", X, Y).reshape(len(X), -1)).reshape(-1, 5, 3)
    yy = (w @ np.einsum("ni,nj->nij", Y, Y).reshape(len(X), -1)).reshape(-1, 3, 3)
    ok = np.linalg.eigvalsh(xx)[:, 0] > 1e-8
    out = np.full((len(w), 2), np.nan)
    s = yy[ok] - xy[ok].transpose(0, 2, 1) @ np.linalg.solve(xx[ok], xy[ok])
    p = np.diagonal(s, axis1=1, axis2=2)
    with np.errstate(invalid="ignore", divide="ignore"):
        out[ok] = s[:, 0, 1:] / np.sqrt(p[:, 0, None] * p[:, 1:])
    return out


for name, (b, l) in pairs.items():
    assert b.index.equals(l.index)
    n = len(l)
    g = {
        k: [u for u in G[k] if u in b and u in l]
        for k in ["M", "T", "E", "F", "S100", "Early", "Complement"]
    }
    print(name, n, {k: len(v) for k, v in g.items()})
    assert all(len(v) >= 2 for v in g.values())
    scores = [np.column_stack([a[v].mean(axis=1) for v in g.values()]) for a in [b, l]]
    print([(x > 0).sum(0) for x in scores])
    if min([(x > 0).sum(0).min() for x in scores]) < 5:
        print("Insufficient nonzero donors")
        continue
    w = np.vstack([np.ones(n), rng.multinomial(n, np.full(n, 1 / n), 10000)])
    B, L = [partial(x, w) for x in scores]
    for j, signal in enumerate(["Early", "Complement"]):
        use = np.isfinite(B[:, j]) & np.isfinite(L[:, j])
        assert use[0] and use.sum() > 9500
        d = L[use, j] - B[use, j]

        def pval(r):
            return 2 * st.t.sf(abs(r) * np.sqrt((n - 6) / (1 - r * r)), n - 6)

        def info(r, lab):
            lo, hi = np.quantile(r[1:], [0.025, 0.975])
            return {lab: r[0], lab + "_lo": lo, lab + "_hi": hi}

        rows.append(
            dict(
                study=name,
                signal=signal,
                partner="S100",
                n=n,
                draws=len(d) - 1,
                **info(B[use, j], "blood_r"),
                **info(L[use, j], "local_r"),
                **info(d, "delta"),
                blood_p=pval(B[0, j]),
                local_p=pval(L[0, j]),
                delta_p=(1 + np.sum(abs(d[1:] - d[0]) >= abs(d[0]))) / len(d),
                **{k + "_genes": "|".join(g[k]) for k in ["M", "T", "E", "F", "S100", signal]},
            )
        )
q = pd.DataFrame(rows)
q[["blood_q", "local_q"]] = st.false_discovery_control(
    q[["blood_p", "local_p"]].values.ravel()
).reshape(-1, 2)
q["delta_q"] = st.false_discovery_control(q.delta_p)
print(q[[k for k in q if "_genes" not in k]].round(4).to_string(index=False))
q.to_csv(D / "public/coupling.tsv", sep="\t", index=False, float_format="%.10g")
