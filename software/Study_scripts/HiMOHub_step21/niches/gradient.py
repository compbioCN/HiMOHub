from response import *


def main():
    slopes = []
    for o in cells():
        org = o["organ"].item()
        dx = o["dx"].item()
        stu = o["unit"].item()
        if dx in ("HC", "Ctrl"):
            continue
        for i, label in enumerate(L):
            pick = np.where((o["c"] == i) & (o["B"][:, 1:3].sum(1) > 0))[0]
            if len(pick) < 50:
                continue
            nm, nt, ne, nf = o["B"][pick, 1:].T
            n = nm + nt
            X = nt / n
            resid = o["adj"][pick]
            if not np.all(np.isfinite(resid)):
                continue
            loc = pd.factorize(
                pd.MultiIndex.from_arrays([o["field"][pick], o["subtype"][pick], n])
            )[0]
            count = np.bincount(loc)

            def norm(x):
                return x - (np.bincount(loc, x) / count)[loc]

            mask = np.abs(norm(X)) > 1e-6
            if mask.sum() < 40:
                continue
            Y = np.c_[X, ne, nf, np.log(o["depth"][pick]), np.log(o["rel"][pick]), resid]
            values = np.apply_along_axis(norm, 0, Y)
            y = fit(values[:, [0] + list(range(5, Y.shape[1]))], values[:, 1:5])[mask]
            # Keep only strata with within-stratum immune mixture variation, including centered cells.
            use = np.bincount(loc, mask)[loc] > 0
            Z = fit(values[use][:, [0] + list(range(5, Y.shape[1]))], values[use][:, 1:5])
            out = {}
            for g in S[i]:
                j = list(P).index(g) + 1
                if Z[:, j].std() < 0.1:
                    continue
                out[g] = np.arctanh((Z[:, j] * Z[:, 0]).mean())
            if i == 3:
                out["Homing minus remodeling"] = out["Homing"] - out["Remodel"]
            if i == 0:
                out["CXCL minus S100"] = out["CXCL"] - out["S100"]
            for g, u in out.items():
                slopes.append(
                    dict(organ=org, unit=stu, anchor=label, program=g, n=use.sum(), estimate=u)
                )
    a = pd.DataFrame(slopes)
    a.to_pickle(T / "continuous.pkl")
    r = contrast(a, ["organ", "anchor", "program"], None, "estimate", "Niche_continuous")
    b = r.set_index(["organ", "anchor", "program"])
    u = b.loc["Colon"].join(b.loc["Kidney"], lsuffix="_colon", rsuffix="_kidney", how="inner")
    u["p"] = np.where(u.effect_colon * u.effect_kidney > 0, np.maximum(u.p_colon, u.p_kidney), 1.0)
    u["q"] = st.false_discovery_control(u.p)
    save(u.reset_index(), "Niche_continuous_shared")
    print(u[["effect_colon", "effect_kidney", "p", "q"]].sort_values("p").round(5).to_string())
    print(r[r.q < 0.1].round(5).to_string(index=False))


if __name__ == "__main__":
    main()
