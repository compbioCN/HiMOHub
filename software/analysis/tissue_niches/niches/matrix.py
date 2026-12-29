from pathlib import Path
import sys, pandas as pd, numpy as np

D = Path(__file__).resolve().parent
R = D.parents[1]
sys.path.insert(0, str(R / "regional_validation/neighborhood"))
from seg import inputs, L, S, P, genes, fit, dummy, cKDTree, z

T = D / "private"
U = D / "public"


def save(x, k):
    x.to_csv(U / (k + ".tsv"), sep="\t", index=False, float_format="%.10g")


def cells():
    for file in sorted(T.glob("sp_*.npz")):
        with np.load(file) as a:
            yield dict(a)


def build():
    for j, (org, unit, dx, field, subtype, xy, c, depth, X) in enumerate(inputs()):
        print(org, j, dx, len(c), flush=True)
        depth = np.asarray(depth, float)
        assert depth.min() > 0
        vals = np.log1p(10000.0 * X / depth[:, None])
        y = np.column_stack(
            [vals[:, [genes.index(g) for g in v.split()]].mean(1) for v in P.values()]
        )
        B = np.zeros((len(c), 5), np.int16)
        rel = np.zeros(len(c))
        fidx = pd.factorize(field)[0]
        for fid in np.unique(fidx):
            a = np.where(fidx == fid)[0]
            if len(a) <= 60:
                continue
            dist, ii = cKDTree(xy[a]).query(xy[a], k=25)
            keep = ii != np.arange(len(a))[:, None]
            keep[:, -1] = ~np.all(keep[:, :24], 1)
            jj = ii[keep].reshape(-1, 24)
            assert (jj != np.arange(len(a))[:, None]).all()
            rel[a] = dist[:, 24] / np.median(dist[:, 24])
            B[a] = np.array([(c[a[jj]] == k).sum(1) for k in range(-1, 4)]).T
        ok = (rel > 0) & (rel <= 1.5)
        assert np.all(B[ok].sum(1) == 24)
        adj = np.full(y.shape, np.nan)
        for q in range(4):
            ix = np.flatnonzero((c == q) & ok)
            if len(ix) < 35:
                continue
            A = np.c_[
                np.ones(len(ix)),
                np.log(depth[ix]),
                np.log(rel[ix]),
                dummy(fidx[ix]),
                dummy(subtype[ix]),
            ]
            adj[ix] = fit(y[ix], A)
        np.savez(
            T / ("sp_%02d.npz" % j),
            organ=org,
            unit=unit,
            dx=dx,
            field=fidx[ok],
            xy=xy[ok],
            c=c[ok],
            B=B[ok],
            adj=adj[ok].astype(np.float32),
            rel=rel[ok],
            depth=depth[ok],
            subtype=np.array(subtype[ok], str),
        )


if __name__ == "__main__":
    build()
