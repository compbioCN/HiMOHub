"""Equal-depth resampling from named reference atlas counts, grouped by selected specimen and broad lineage."""

import os, sys, json
from pathlib import Path
import pandas as pd, numpy as np, scipy.sparse as sp
from scipy.stats import spearmanr
from concurrent.futures import ProcessPoolExecutor

P = Path(__file__).resolve().parent
disc = P.parent / "discovery"
out = P / "downsample"
out.mkdir(exist_ok=True)
sys.path.insert(0, str(disc))
from assemble import read_csr, arr, rel, src

sel = pd.read_csv(
    disc / "scores.tsv.gz",
    sep="\t",
    dtype={"dx": str},
    low_memory=False,
    usecols=[
        "p",
        "cluster",
        "dn",
        "depth",
        "sid",
        "donor",
        "dx",
        "T_IFN",
        "M_IFN",
        "E_DUOX",
        "project",
    ],
)
sel = sel[(sel.dn >= 100) & (sel.depth >= 10000)]
sets = pd.read_csv(disc / "sets.tsv", sep="\t").set_index("key").genes
ix = arr("archive_row")
sc = arr("source_index")
lin = arr("lineage")
sid = np.load(disc / "sid.npy", mmap_mode="r")
assert np.array_equal(ix, np.load(rel / "analysis_rows.npy", mmap_mode="r")) and len(ix) == 23031807
vocab = json.load(open(disc / "population/categories.json"))
G = pd.Index(pd.read_csv(src / "core/genes.tsv", sep="\t", keep_default_na=False).gene)
units = pd.read_csv(rel / "units.tsv", sep="\t")
jobs = [
    ("218acb_blood", "T", "T_IFN"),
    ("218acb_blood", "MonoMac", "M_IFN"),
    ("0e5c75_ileum", "Epithelial", "E_DUOX"),
]


def row_counts(r):
    p, typ, key, sids, genes, measured, unit, frm, to, path = r
    a, b = ix.searchsorted([frm, to])
    pos = np.flatnonzero((lin[a:b] == vocab["lineage"].index(typ)) & np.isin(sid[a:b], sids)) + a
    if not len(pos):
        return
    mapping = np.load(src / "core/units" / unit / "genes.npy")
    coeff = np.zeros((len(mapping), 1 + len(genes)), dtype="int32")
    coeff[np.isin(mapping, measured), 0] = 1
    for i, g in enumerate(genes):
        coeff[mapping == g, i + 1] = 1
    raw = read_csr(src / path)
    mat = raw[sc[pos]].astype("int32")
    vals = (mat @ sp.csr_matrix(coeff)).toarray()
    return sid[pos].copy(), pos, vals


def main():
    tables = []
    stats = []
    for seed, (p, typ, key) in enumerate(jobs):
        sub = sel[(sel.p == p) & (sel.cluster == typ)].sort_values("sid")
        assert sub.sid.is_unique and sub.donor.is_unique
        measured = np.load(disc / "counts" / (p + ".genes.npy"))
        genes = G.get_indexer(sets[key].split("|"))
        genes = genes[np.isin(genes, measured)]
        assert len(genes) >= 24 and genes.min() >= 0
        rng = np.random.default_rng(4753 + seed)
        q = units[units.project.isin(sub.project)]
        params = [
            (p, typ, key, sub.sid.values, genes, measured, r.unit, r.start, r.stop, r.matrix)
            for r in q.itertuples()
        ]
        with ProcessPoolExecutor(7) as pool:
            outcome = [z for z in pool.map(row_counts, params) if z is not None]
        ss, positions, Y = [np.concatenate(v) for v in zip(*outcome)]
        order = np.argsort(ss, kind="stable")
        ss = ss[order]
        Y = Y[order]
        positions = positions[order]
        assert np.all(ss >= 0) and len(ss) == sub.dn.sum()
        np.savez_compressed(
            out / (key + ".npz"), sid=ss, analysis_position=positions, counts=Y, genes=genes
        )

        def score(mat):
            return np.log2(1 + 1e6 * mat[1:].astype(float) / (float(mat[0]) + 1)).mean()

        rows = []
        for r in sub.itertuples():
            left = ss.searchsorted(r.sid)
            right = ss.searchsorted(r.sid, side="right")
            assert right - left == r.dn
            chunk = Y[left:right]
            full = chunk.sum(0)
            assert int(full[0]) == r.depth and abs(score(full) - getattr(r, key)) < 1e-6
            for rep in range(10):
                ii = rng.choice(len(chunk), 100, replace=False)
                for n in (20, 50, 100):
                    v = chunk[ii[:n]].sum(0)
                    rows.append(
                        dict(
                            p=p,
                            signature=key,
                            lineage=typ,
                            sid=r.sid,
                            dx=r.dx,
                            original_cells=r.dn,
                            depth=n,
                            rep=rep,
                            full=getattr(r, key),
                            estimate=score(v),
                            mapped=int(v[0]),
                        )
                    )
        d = pd.DataFrame(rows)
        tables.append(d)
        for (n, rep), u in d.groupby(["depth", "rep"]):
            stats.append(
                dict(
                    p=p,
                    signature=key,
                    lineage=typ,
                    depth=n,
                    rep=rep,
                    n=len(u),
                    rho=u.full.corr(u.estimate, method="spearman"),
                    pearson=u.full.corr(u.estimate),
                    mae=abs(u.estimate - u.full).mean(),
                    bias=(u.estimate - u.full).mean(),
                )
            )
        print(key, len(sub), sub.dn.sum(), len(genes), flush=True)
        pd.DataFrame(stats).to_csv(out / "correlations.tsv", sep="\t", index=False)
        pd.concat(tables).to_csv(out / "values.tsv", sep="\t", index=False)
    z = (
        pd.DataFrame(stats)
        .groupby(["signature", "depth"])
        .agg(
            n=("n", "first"),
            median=("rho", "median"),
            lo=("rho", "min"),
            hi=("rho", "max"),
            mae=("mae", "mean"),
            bias=("bias", "mean"),
        )
        .reset_index()
    )
    z.to_csv(out / "summary.tsv", sep="\t", index=False)
    print(z.to_string(index=False))


if __name__ == "__main__":
    main()
