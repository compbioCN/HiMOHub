"""Quantify composition error using observed, donor-specific four-lineage blood pseudomixtures."""

from pathlib import Path
import os, numpy as np, pandas as pd
from scipy.sparse import load_npz
from scipy.optimize import nnls
from scipy.stats import spearmanr

P = Path(__file__).resolve().parent
disc = P.parent / "discovery"
out = P / "mixture"
out.mkdir(exist_ok=True)
os.chdir(out)


def wr(d, f):
    pd.DataFrame(d).to_csv(f + ".tsv", sep="\t", index=False)


u = pd.read_csv(disc / "units.tsv.gz", sep="\t", dtype={"dx": str}, low_memory=False)
# units.tsv.gz is computed from frozen analysis_rows.npy using discovery/prepare.py and matrices.py.
assert np.load(P.parents[1] / "reference_atlas/release/analysis_rows.npy", mmap_mode="r").shape == (
    23031807,
)
types = ["T", "B", "NK", "MonoMac"]
q = u[
    (u.region == "blood")
    & u.cluster.isin(types)
    & (u.dn >= 20)
    & (u.depth >= 10000)
    & (u.modality == "cell")
].copy()
q = q[q.groupby("sid").cluster.transform("nunique") == 4].sort_values(["p", "sid", "cluster"])
q = (
    q.set_index(["sid", "cluster"])
    .loc[pd.MultiIndex.from_product([q.sid.unique(), types])]
    .rename_axis(["sid", "cluster"])
    .reset_index()
)
assert q.groupby("sid").size().eq(4).all()
assert not q.drop_duplicates("sid").duplicated(["block", "donor"]).any()
q = q.reset_index(drop=True)
G = pd.read_csv(
    P.parents[1] / "reference_atlas/core/genes.tsv", sep="\t", keep_default_na=False
).gene.to_numpy()
pfiles = sorted(q.p.unique())
m = {p: np.load(disc / "counts" / (p + ".genes.npy")) for p in pfiles}
keep = np.array(sorted(set.intersection(*[set(v) for v in m.values()])))
Y = np.empty((len(q), len(keep)), dtype="float32")
for p, v in q.groupby("p"):
    X = load_npz(disc / "counts" / (p + ".npz"))
    Y[v.index] = X[v.id.values, :][:, pd.Index(m[p]).get_indexer(keep)].toarray()
assert np.all(Y.sum(1) > 0)
g = pd.Index(G[keep])
modules = pd.read_csv(P / "bulk/weights.tsv", sep="\t")
omit = set(modules[modules.module.isin(["0102_Blood_06", "0102_Blood_12"])].gene)
for a in pd.read_csv(disc / "sets.tsv", sep="\t").itertuples():
    if a.key in ["T_IFN", "M_IFN"]:
        omit.update(a.genes.split("|"))
eligible = ~g.str.match("^(MT-|RPS|RPL|TR[ABDG][VJC]|IG[HKL][VJC])") & ~g.isin(omit)
wr(dict(gene=g, eligible=eligible), "genes")
Y = Y.reshape(-1, 4, len(keep))
lib = Y.sum(2).astype(float)
counts = q.dn.values.reshape(-1, 4).astype(float)
exp = Y * 1e6 / lib[:, :, None]
truth = counts / counts.sum(1, keepdims=True)
molecules = lib / lib.sum(1, keepdims=True)
ratio = lib / counts
ratio = ratio / np.exp(np.log(ratio).mean(1, keepdims=True))
info = q[q.cluster == "T"].reset_index(drop=True)
ref = []
records = []
errors = []
for block in info.block.unique():
    train = info[(info.block != block) & (info.dx == "Ref")]
    assert len(train) > 10 and train.block.nunique() >= 2
    # Mean expression and median depth ratios within each study, equal study weights.
    trainids = list(train.groupby("block").groups.values())
    mean = np.mean([exp[i].mean(0) for i in trainids], axis=0)
    bias = np.mean([np.median(ratio[i], axis=0) for i in trainids], axis=0)
    rps = []
    checks = []
    for t, typ in enumerate(types):
        rival = np.delete(mean, t, axis=0).max(0)
        rank = (mean[t] - rival) / (np.sqrt(mean[t] + rival + 10))
        rank[~eligible] = -np.inf
        sel = np.argsort(-rank)[:50]
        assert rank[sel].min() > 0
        rps.extend(sel[::2])
        checks.extend(sel[1::2])
        for j, k in enumerate(sel):
            d = dict(
                test_block=block,
                training_blocks=len(trainids),
                training_refs=len(train),
                lineage=typ,
                rank=j + 1,
                marker=g[k],
                panel="fit" if j % 2 == 0 else "check",
                ratio=bias[t],
            )
            ref.append({**d, **dict(zip(types, mean[:, k]))})
    assert len(set(rps + checks)) == 200
    mat = mean[:, rps].T
    scaled = mat.max(1)
    for i in info.index[info.block == block]:
        r = info.loc[i]
        mix = Y[i].sum(0) * 1e6 / lib[i].sum()
        a, _ = nnls(mat / scaled[:, None], mix[rps] / scaled)
        b = a / a.sum()
        cell = b / bias
        cell /= cell.sum()
        held = b @ mean[:, checks]
        meas = mix[checks]
        obs = np.log2(1 + meas)
        est = np.log2(1 + held)
        for t, typ in enumerate(types):
            records.append(
                dict(
                    p=r.p,
                    block=block,
                    dx=r.dx,
                    sid=r.sid,
                    project=r.project,
                    lineage=typ,
                    profiles=int(counts[i, t]),
                    truth=truth[i, t],
                    estimate=cell[t],
                    rna_truth=molecules[i, t],
                    rna_estimate=b[t],
                    cell_error=cell[t] - truth[i, t],
                    rna_error=b[t] - molecules[i, t],
                )
            )
        errors.append(
            dict(
                p=r.p,
                block=block,
                dx=r.dx,
                sid=r.sid,
                n_fit=100,
                n_check=100,
                rho=spearmanr(obs, est).statistic,
                mae=np.mean(abs(est - obs)),
            )
        )
out = pd.DataFrame(records)
wr(out, "recovery")
wr(ref, "reference")
wr(errors, "marker_check")
for level in [["lineage"], ["p", "lineage"]]:
    rows = []
    for names, d in out.groupby(level):
        rows.append(
            dict(
                **dict(zip(level, names)),
                n=len(d),
                mae=abs(d.cell_error).mean(),
                bias=d.cell_error.mean(),
                q95=abs(d.cell_error).quantile(0.95),
                rho=d.truth.corr(d.estimate, method="spearman"),
                rna_mae=abs(d.rna_error).mean(),
                rna_bias=d.rna_error.mean(),
                rna_rho=d.rna_truth.corr(d.rna_estimate, method="spearman"),
            )
        )
    print(pd.DataFrame(rows).head().to_string(index=False))
    wr(rows, "by_" + "_".join(level))
print(
    "blocks",
    out.block.nunique(),
    "subjects",
    out.sid.nunique(),
    "profiles",
    out.profiles.sum(),
    "genes",
    len(keep),
    "median rho",
    pd.DataFrame(errors).rho.median(),
)
