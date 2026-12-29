"""Estimate serum-conditioned gut scores, retaining the 186 distinct primary IBDome participants."""

from pathlib import Path
import pandas as pd, numpy as np
from scipy import stats as st
import statsmodels.api as sm
from sklearn.model_selection import StratifiedKFold

D = Path(__file__).resolve().parent
R = D.parents[1]
ten = R / "program_families/clinical/data"
prev = R / "program_catalog/clinical/data"


def read(f, d=D):
    return pd.read_table(d / (f + ".tsv"))


def save(x, f):
    x.to_csv(D / (f + ".tsv"), sep="\t", index=False, float_format="%.11g")


index = read("index_site", ten)
score = read("ibdome_scores", prev).query("index_visit")
context = read("conditional_input", prev)
cat = read("names", R / "program_catalog/atlas13").set_index("signature")
sets = list(score.filter(regex="^PF").columns)
bio = index.merge(score[["site_idx"] + sets], on="site_idx", validate="1:1")
assert len(bio) == bio.person.nunique() == 186 and len(sets) == 36
assert np.allclose(
    bio[["site_idx", "pathology", "age", "IPSS"]], context[["site_idx", "pathology", "age", "IPSS"]]
)
assert np.allclose(
    bio[["site_idx", "pathology", "age", "IPSS"]], score[["site_idx", "pathology", "age", "IPSS"]]
)
assert bio.dx.tolist() == score.dx.tolist() == context.dx.tolist()
bio["Berlin"] = bio.center.eq("Berlin").astype(int)
protein = list(index.filter(regex="^OID").columns)
assert len(protein) == 92
clinical = ["age", "female", "ileal", "resected", "Berlin"]
ip = clinical + ["IPSS"]
extra = ["PF004", "PF009", "PF011", "PTPRC", "EPCAM", "CD68"]
ctx = context.merge(index[["site_idx"] + protein], on="site_idx")


def standard(x):
    return (x - np.mean(x, axis=0)) / np.maximum(np.std(x, axis=0), 1e-9)


def pcs(u):
    x = u[protein].values
    keep = np.isfinite(x).mean(0) >= 0.80
    x = x[:, keep]
    x = standard(np.where(np.isfinite(x), x, np.nanmedian(x, axis=0)))
    U, s, V = np.linalg.svd(x, full_matrices=False)
    return U * np.sqrt(len(u)), s**2 / (s**2).sum(), V, np.array(protein)[keep]


def fit(x, y, K):
    K = np.column_stack([np.ones(len(K)), K])
    X = np.column_stack([K, x])
    assert np.linalg.matrix_rank(X) == X.shape[1]
    m = sm.OLS(y, X).fit(cov_type="HC3", use_t=True)
    return dict(
        beta=m.params[-1],
        se=m.bse[-1],
        lo=m.conf_int()[-1, 0],
        hi=m.conf_int()[-1, 1],
        p=m.pvalues[-1],
        df=m.df_resid,
        max_h=m.get_influence().hat_matrix_diag.max(),
    )


def tmain():
    rows = []
    loads = []
    for spec, u, gs in [
        ("Serum", bio, sets),
        ("SerumCell", ctx, [k for k in sets if k not in extra]),
    ]:
        for dx, s in u.groupby("dx"):
            U, var, V, names = pcs(s)
            kept = np.searchsorted(np.cumsum(var), 0.7) + 1
            print(spec, dx, len(s), len(names), kept, var[:kept].sum())
            if spec == "Serum":
                for z in range(kept):
                    for a, v in zip(names, V[z]):
                        loads.append(
                            dict(dx=dx, component=z + 1, assay=a, weight=v, variance=var[z])
                        )
            cov = ip + (extra if spec == "SerumCell" else [])
            K = np.c_[s[cov].values, U[:, :kept]]
            y = standard(s.pathology.values)
            for g in gs:
                x = standard(s[g].values)
                rows.append(
                    dict(
                        model=spec,
                        dx=dx,
                        program=g,
                        label=cat.loc[g, "short"],
                        n=len(s),
                        **fit(x, y, K),
                    )
                )
    z = pd.DataFrame(rows)
    assert z.max_h.max() < 1 - 1.0e-6
    z["q"] = z.groupby("model").p.transform(st.false_discovery_control)
    save(z, "BloodModel")
    save(pd.DataFrame(loads), "BloodAxes")
    print(
        "direct",
        z.query("q<.05")[["model", "dx", "program", "label", "beta", "q"]]
        .round(3)
        .to_string(index=False),
    )
    records = []
    for (spec, g), u in z.groupby(["model", "program"]):
        a, b = [u.set_index("dx").loc[k] for k in ["CD", "UC"]]
        w = u.se**-2
        x = np.average(u.beta, weights=w)
        se = 1 / np.sqrt(sum(w))
        df = u.df.min()
        gap = b.beta - a.beta
        se2 = np.hypot(a.se, b.se)
        records.append(
            dict(
                model=spec,
                program=g,
                label=cat.loc[g, "short"],
                CD=a.beta,
                UC=b.beta,
                mean=x,
                lo=x - st.t.ppf(0.975, df) * se,
                hi=x + st.t.ppf(0.975, df) * se,
                p=2 * st.t.sf(abs(x / se), df),
                p_joint=max(a.p, b.p) if a.beta * b.beta > 0 else 1,
                gap=gap,
                gap_lo=gap - st.t.ppf(0.975, df) * se2,
                gap_hi=gap + st.t.ppf(0.975, df) * se2,
                p_gap=2 * st.t.sf(abs(gap / se2), df),
            )
        )
    v = pd.DataFrame(records)
    for k in ["", "_joint", "_gap"]:
        v["q" + k] = v.groupby("model")["p" + k].transform(st.false_discovery_control)
    save(v, "BloodMeta")
    print(
        "joint",
        v.query('q_joint<.05 or q_gap<.05 or (model=="SerumCell" and q<.05)')[
            ["model", "label", "CD", "UC", "q_joint", "q", "q_gap"]
        ]
        .round(4)
        .to_string(index=False),
    )


if __name__ == "__main__":
    tmain()
