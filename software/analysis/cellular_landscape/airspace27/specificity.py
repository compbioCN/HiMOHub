from common import *
from scipy.stats import rankdata


def calculate():
    x = pd.read_pickle(Q / "validation.pkl")[0]
    x = x[x.history.eq("Resolved") & x.study.isin(["GSE100833", "GSE112366"])]
    x = (
        x.groupby(["study", "pid", "visit"])[
            ["Defense", "Other defense", "Gland"]
            + list(M.keys() & set(x.columns))
            + ["HLA-DRA", "WNT2B"]
        ]
        .mean()
        .unstack("visit")
    )
    assert len(x) == 35
    rng = np.random.default_rng(765)
    B = 20000

    def boot(h):
        cap = h.groupby("study")
        cov = 0
        for k, d in cap:
            a = d.to_numpy()
            b = np.r_[np.arange(len(a))[None], rng.integers(len(a), size=(B, len(a)))]
            t = rankdata(a[b], axis=1)
            st = t.std(1, keepdims=True)
            with np.errstate(invalid="ignore", divide="ignore"):
                r = (t - t.mean(1, keepdims=True)) / st
            cov += r.transpose(0, 2, 1) @ r
        return cov / len(h)

    y = []
    for ep in ["Change", "Follow-up"]:
        keys = [
            "Defense",
            "Other defense",
            "Gland",
            "Adhesion",
            "IL1B",
            "Plasma",
            "IgG",
            "HLA-DRA",
            "WNT2B",
            "Myeloid",
            "Endothelium",
            "T cells",
            "Fibroblast",
            "Activated stroma",
            "CA4",
        ]
        z = x.xs(ep, level="visit", axis=1)[keys]
        S = boot(z)
        for j in range(3, len(keys)):
            for k in range(2):
                t = S[:, k, j] - S[:, 2, j]
                v = t[1:][np.isfinite(t[1:])]
                assert len(v) >= 0.99 * B
                lo, hi = np.quantile(v, [0.025, 0.975])
                p = min(1.0, 2 * (min((v <= 0).sum(), (v >= 0).sum()) + 1) / (len(v) + 1))
                y.append(
                    dict(
                        study="GSE100833 and GSE112366",
                        people=len(z),
                        sites=44,
                        visit=ep,
                        first=keys[k],
                        second="Gland",
                        partner=keys[j],
                        rhoFirst=S[0, k, j],
                        rhoSecond=S[0, 2, j],
                        beta=t[0],
                        lo=lo,
                        hi=hi,
                        p=p,
                    )
                )
    m, a, b, _ = pd.read_pickle(Q / "cells.pkl")
    temp = pd.read_pickle(W / "core26/private/bowel.pkl").query(
        "history=='Resolved' and ind==1 and study in ['GSE100833','GSE112366']"
    )
    assert temp.pid.nunique() == 27
    for ep in ["Change", "Follow-up"]:
        z = x.xs(ep, level="visit", axis=1)[keys]
        z = z[z.index.get_level_values("pid").isin(temp.pid)]
        S = boot(z)
        for j in range(3, len(keys)):
            for k in range(2):
                t = S[:, k, j] - S[:, 2, j]
                v = t[1:][np.isfinite(t[1:])]
                assert len(v) >= 0.99 * B
                lo, hi = np.quantile(v, [0.025, 0.975])
                p = min(1.0, 2 * (min((v <= 0).sum(), (v >= 0).sum()) + 1) / (len(v) + 1))
                y.append(
                    dict(
                        study="Active induction",
                        people=len(z),
                        sites=len(temp),
                        visit=ep,
                        first=keys[k],
                        second="Gland",
                        partner=keys[j],
                        rhoFirst=S[0, k, j],
                        rhoSecond=S[0, 2, j],
                        beta=t[0],
                        lo=lo,
                        hi=hi,
                        p=p,
                    )
                )
        c = b - a if ep == "Change" else b
        for partner in [
            "IL6 Fib",
            "WNT2B Fib",
            "MHC-II Fib",
            "ACTA2 Fib",
            "Fibroblast",
            "T cells",
            "Plasma",
            "Myeloid",
            "IL1B",
            "C1Q",
            "IgG",
            "CA4 | Adhesion",
            "Venous | Adhesion",
        ]:
            v0 = c[m.history.eq("IN")][["Epithelial Defense", "Epithelial Gland", partner]].dropna()
            z = v0.groupby(m.donor).mean().assign(study="GSE282122").set_index("study", append=True)
            S = boot(z)
            t = S[:, 0, 2] - S[:, 1, 2]
            v = t[1:][np.isfinite(t[1:])]
            assert len(v) >= 0.99 * B
            lo, hi = np.quantile(v, [0.025, 0.975])
            p = min(1.0, 2 * (min((v <= 0).sum(), (v >= 0).sum()) + 1) / (len(v) + 1))
            y.append(
                dict(
                    study="GSE282122",
                    people=len(z),
                    sites=len(v0),
                    visit=ep,
                    first="Epithelial Defense",
                    second="Epithelial Gland",
                    partner=partner,
                    rhoFirst=S[0, 0, 2],
                    rhoSecond=S[0, 1, 2],
                    beta=t[0],
                    lo=lo,
                    hi=hi,
                    p=p,
                )
            )
    a = write(y, "contrast", ["study", "visit"])
    print(a.query("q<.1").round(4).to_string(index=False))


if __name__ == "__main__":
    calculate()
