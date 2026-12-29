from scan import *
from scipy.stats import rankdata

V = unique("PF068", "PF001")
E = unique("PF001", "PF068")
arms = {
    k: tuple(gs.split("|"))
    for k, gs in zip(
        *(read(home / "program_catalog/coordination/arm_definitions.tsv")[["arm", "genes"]].values.T)
    )
}
assert set(arms["Early TF"] + arms["Cytokine"]) <= set(E)
arms.update({"Early": E, "Vascular": V})


def regression(z, w, columns):
    X = np.c_[np.ones(len(z)), columns]
    df = len(z) - np.linalg.matrix_rank(X) - 1
    U = residual(X, np.column_stack([z, w]))
    return U[:, 0] @ U[:, 1], df


def run():
    table = read("cell_sources.tsv")
    rows = []
    dots = []
    dr = []
    for l in ["Epithelial", "Fibroblast", "Endothelial", "T", "B", "Mural"]:
        ref = table.query('left=="MonoMac" and right==@l and A=="PF068" and B=="PF001"')
        for key, (a, b) in frameiter(["MonoMac", l]):
            u = ref[(ref.project == key["project"]) & (ref.tissue == key["tissue"])]
            if not len(u):
                continue
            K = design((a, b))
            values = {
                side + "_" + k: score(gs)[0][d.rid.values]
                for k, gs in arms.items()
                for d, side in [(a, "M"), (b, "R")]
            }
            gene = {g: score((g,))[0][a.rid.values] for g in V}
            U = residual(K, np.column_stack([values["M_Vascular"], values["R_Early"]]))
            assert np.isclose(U[:, 0] @ U[:, 1], u.r.item())
            for ri, idx in enumerate(a.index):
                dots.append(
                    dict(
                        **key,
                        partner=l,
                        uid=idx,
                        M=U[ri, 0] * np.sqrt(len(a)),
                        E=U[ri, 1] * np.sqrt(len(a)),
                        **{k: g[ri] for k, g in values.items()},
                    )
                )
            for mode, terms in {
                "Basic": [],
                "Stress and IFN": ["M_Stress", "R_Stress", "M_IFN", "R_IFN"],
                "Early in myeloid cells": ["M_Early"],
                "Both reciprocal states": ["M_Early", "R_Vascular"],
            }.items():
                X = np.column_stack([K] + [rankdata(values[k]) for k in terms])
                if not np.isfinite(X).all():
                    continue
                for i, g in [("Vascular", values["M_Vascular"])] + list(gene.items()):
                    if not np.isfinite(g).all() or (g > 0).mean() < 0.4:
                        continue
                    for j in ["Early", "Early TF", "Cytokine"]:
                        w = values["R_" + j]
                        if not np.isfinite(w).all() or max((w == 0).mean(), (g == 0).mean()) > 0.4:
                            continue
                        rho, df = regression(g, w, X)
                        if df < 5:
                            continue
                        rows.append(
                            dict(**key, partner=l, mode=mode, myeloid=i, arm=j, r=rho, df=df)
                        )
    z = pd.DataFrame(rows)
    save(z, "branch_source")
    save(pd.DataFrame(dots), "paired_dots")
    fits = []
    for (l, mode, m, arm), t in z.groupby(["partner", "mode", "myeloid", "arm"]):
        if len(t) < 5:
            continue
        b = meta(t.r.values, t.df.values)
        fits.append(
            dict(
                partner=l,
                mode=mode,
                myeloid=m,
                arm=arm,
                sources=len(t),
                donors=t.n.sum(),
                r=b[0],
                lo=b[1],
                hi=b[2],
                p=b[3],
            )
        )
    f = bh(pd.DataFrame(fits))
    save(f, "branch_tests")
    print(
        f.query('q<.05 or (partner=="Epithelial" and myeloid=="Vascular")')
        .head(70)
        .to_string(index=False)
    )
    p = (
        z[z.myeloid.eq("Vascular")]
        .pivot(index=["partner", "mode", "source"], columns="arm", values="r")
        .dropna()
        .reset_index()
    )
    p["delta"] = p["Cytokine"] - p["Early TF"]
    save(p, "branch_delta")
    fits = []
    for (l, m), t in p.groupby(["partner", "mode"]):
        if len(t) < 5:
            continue
        a = t.delta.values
        lo, hi = st.t.interval(0.95, len(a) - 1, loc=a.mean(), scale=st.sem(a))
        fits.append(
            dict(
                partner=l,
                mode=m,
                sources=len(t),
                TF=t["Early TF"].mean(),
                cytokine=t.Cytokine.mean(),
                delta=a.mean(),
                lo=lo,
                hi=hi,
                p=st.ttest_1samp(a, 0).pvalue,
            )
        )
    y = bh(pd.DataFrame(fits))
    save(y, "branch_difference")
    print(y.head(8))


if __name__ == "__main__":
    run()
