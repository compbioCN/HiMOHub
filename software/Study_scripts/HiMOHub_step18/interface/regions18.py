from spot18 import *

G = {**{g: g for g in Xgenes}, "Local4": " ".join(Xgenes), **Proj}


def run():
    raw = []
    assoc = []
    maps = []
    for f in sorted((V / "intermediate").glob("*.npz")):
        if not (S35 / "local" / ("zone" + f.stem + ".npz")).exists():
            continue
        o = dict(np.load(f))
        meta = {k: str(o[k]) for k in ["src", "study", "group", "dx", "donor", "sec"]}
        xy = np.c_[o["col"], np.sqrt(3) * o["row"]] * 0.5
        A = cKDTree(xy).sparse_distance_matrix(cKDTree(xy), 1.01, output_type="coo_matrix").tocsr()
        A.data[:] = 1
        assert np.all(A.diagonal() == 1)
        n = len(xy)
        umi = A @ o["umi"]
        det = A @ o["det"]
        nbr = A.sum(1).A1
        z = pd.DataFrame(np.log1p((A @ o["counts"]) * 1e4 / umi[:, None]), columns=o["genes"])
        depth = np.c_[np.ones(n), np.log(umi), np.log(det), nbr]
        ok = nbr >= 4
        old = dict(np.load(S35 / "local" / ("zone" + f.stem + ".npz")))
        assert np.allclose(xy[ok], old["xy"])
        m = np.column_stack([z[s.split()].mean(axis=1) for s in markers.values()])[ok]
        assert np.allclose(old["scores"][:, :4], fitres(m, depth[ok]))
        assert np.isfinite(z[" ".join(G.values()).split()]).all().all()
        X = np.column_stack([z[s.split()].mean(axis=1) for s in G.values()])[ok]
        allfit = fitres(X, depth[ok])
        high = old["joint"]
        ref = old["ref"]
        ef = (old["scores"][:, 2:4] >= np.quantile(old["scores"][:, 2:4], 0.25, axis=0)).all(1) & (
            m[:, 2:4] > 0
        ).all(1)
        assert ef[high | ref].all()
        for k, signal in enumerate(G):
            if np.isfinite(allfit[:, k]).all():
                raw.append(
                    dict(
                        **meta,
                        signal=signal,
                        n_joint=high.sum(),
                        n_ref=ref.sum(),
                        delta=allfit[high, k].mean() - allfit[ref, k].mean(),
                    )
                )
        for model, B in [("Depth", depth[ok]), ("Adjusted", np.c_[depth[ok], m])]:
            if ef.sum() < 30:
                continue
            Y = fitres(X[ef], B[ef])
            for anchor in ["Local4", "Local3", "S100"]:
                x = Y[:, list(G).index(anchor)]
                for target in ["Early", "S100trim", "Complement"]:
                    if set(G[anchor].split()) & set(G[target].split()):
                        continue
                    y = Y[:, list(G).index(target)]
                    r = np.mean(x * y)
                    if np.isfinite(r):
                        assoc.append(
                            dict(
                                **meta,
                                model=model,
                                anchor=anchor,
                                target=target,
                                n=ef.sum(),
                                r=r,
                                fisher=np.arctanh(np.clip(r, -0.999999, 0.999999)),
                            )
                        )
        np.savez_compressed(
            I / ("zone" + f.stem + ".npz"), xy=xy[ok], joint=high, ref=ref, ef=ef, scores=allfit
        )
    save(pd.DataFrame(raw), "regions")
    save(pd.DataFrame(assoc), "assoc")


if __name__ == "__main__":
    run()
