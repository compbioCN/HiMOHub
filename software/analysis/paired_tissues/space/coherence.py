"""Joint expression score measured at each epithelial anchor in four lineages separately."""

from itertools import combinations
from niche import *


def run():
    out = []
    split = []
    disjoint = []
    sig = {**P, "C1Q": "C1QB C1QC", "ECM": "COL3A1 LUM MGP RAMP3"}
    for key, s in P.items():
        for half in range(2):
            sig[(key, half)] = " ".join(s.split()[half::2])
    for org, unit, dx, field, subtype, xy, c, depth, X in inputs():
        K = 24
        H = []
        for j in np.unique(field):
            ix = np.flatnonzero(field == j)
            if len(ix) < K + 1:
                continue
            d, i = cKDTree(xy[ix]).query(xy[ix], k=K + 1)
            a = (d[:, -1] / np.median(d[:, -1]) <= 1.5) & (d[:, -1] > 0) & (c[ix] == 2)
            if a.any():
                nh = ix[i[a, :]]
                complete = np.column_stack([(c[nh] == q).any(1) for q in range(4)]).all(1)
                if complete.any():
                    H.append(nh[complete])
        if not H:
            continue
        H = np.vstack(H)
        if len(H) < 50:
            continue
        idx = np.unique(H)
        if min([(c[idx] == q).sum() for q in range(4)]) < 10:
            continue
        zmat = np.zeros((len(c), len(sig)))
        for q in range(4):
            ix = np.flatnonzero(c == q)
            y = np.log1p(X[ix] * 10000.0 / depth[ix, None])
            scores = np.column_stack(
                [y[:, [gs.index(g) for g in s.split()]].mean(axis=1) for s in sig.values()]
            )
            design = np.c_[
                np.ones(len(ix)),
                np.log(depth[ix]),
                pd.get_dummies(field[ix], dtype=float, drop_first=True).values,
                pd.get_dummies(subtype[ix], dtype=float, drop_first=True).values,
            ]
            zmat[ix] = fitres(scores, design)
        A = np.stack(
            [
                ((c[H] == q)[:, :, None] * np.where((c[H] == q)[:, :, None], zmat[H], 0)).sum(
                    axis=1
                )
                / (c[H] == q).sum(axis=1)[:, None]
                for q in range(4)
            ],
            axis=1,
        )
        assert A.shape == (len(H), 4, len(sig))
        # Keep the specimen-level neighborhood score arrays for reconstruction.
        np.savez_compressed(
            I / ("scores_" + unit + ".npz"),
            scores=A,
            anchors=H[:, 0],
            signatures=np.array([str(s) for s in sig]),
        )
        for k, key in enumerate(P):
            y = A[:, :, 6 + 2 * k : 8 + 2 * k]
            if not np.isfinite(y).all() or y.std(axis=0).min() < 1e-9:
                continue
            cc = np.corrcoef(y.reshape(len(y), 8).T)
            v = [
                (cc[2 * i, 2 * j + 1] + cc[2 * i + 1, 2 * j]) * 0.5
                for i, j in combinations(range(4), 2)
            ]
            disjoint.append(
                dict(organ=org, dx=dx, unit=unit, anchors=len(H), signal=key, mean_r=np.mean(v))
            )
        for j, k, lab in [
            (4, 5, "C1Q_to_matrix"),
            (5, 4, "Matrix_to_C1Q"),
            (4, 4, "C1Q_to_C1Q"),
            (5, 5, "Matrix_to_matrix"),
        ]:
            a, b = A[:, 0, j], A[:, 3, k]
            if np.isfinite(a).all() and np.isfinite(b).all() and min(a.std(), b.std()) > 1e-9:
                split.append(
                    dict(
                        organ=org,
                        dx=dx,
                        unit=unit,
                        anchors=len(H),
                        signal=lab,
                        r=np.corrcoef(a, b)[0, 1],
                    )
                )
        for k, key in enumerate(P):
            y = A[:, :, k]
            if not np.all(np.isfinite(y)) or y.std(axis=0).min() < 1e-9:
                continue
            cor = np.corrcoef(y.T)
            v = {names[i] + "_" + names[j]: cor[i, j] for i, j in combinations(range(4), 2)}
            out.append(
                dict(
                    organ=org,
                    dx=dx,
                    unit=unit,
                    anchors=len(H),
                    signal=key,
                    mean_r=np.mean(list(v.values())),
                    **v,
                )
            )
    save(pd.DataFrame(out), "coherence")
    save(pd.DataFrame(split), "split")
    save(pd.DataFrame(disjoint), "disjoint")


if __name__ == "__main__":
    run()
