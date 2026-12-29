"""Extract the exact V20 bulk case set and its original comparison units."""

import sys
from pathlib import Path
import pandas as pd, numpy as np
from types import SimpleNamespace

D = Path(__file__).resolve().parent
R = D.parents[1]
W = R / "regional_validation"
P = D / "public"
Q = D / "private"
sys.path.insert(0, str(R / "program_catalog/discovery"))
import transfer as tx


def rd(path):
    return pd.read_table(path, dtype=str, keep_default_na=False)


def out(t, name):
    t.to_csv(P / (name + ".tsv"), sep="\t", index=False, float_format="%.10g")


catalog = rd(W / "landscape/catalog.tsv")
pair1 = ["CXCL8", "S100A12"]
pair2 = ["CXCL9", "CXCL10"]
excluded = pair1 + pair2
M = rd(W / "convergence/public/Bulk_pairs.tsv").drop_duplicates("block")
blocks = {
    "M": "TYROBP FCER1G CSF1R AIF1 LST1",
    "T": "TRAC CD3D CD3E CD2",
    "F": "DCN LUM COL1A1 COL3A1",
    "E": "KRT8 KRT18 KRT19 EPCAM",
}
tx.genes = sorted(set(tx.genes + excluded + " ".join(blocks.values()).split()))
tk = tx.plans[tx.plans.idx.isin(M.idx)].copy()
assert tk.block.nunique() == len(tk) == 35


def scale(y, mask):
    a = y.loc[mask]
    return (y - a.mean()) / a.std(ddof=0)


def run():
    data = []
    expr = []
    coverage = []
    X = {}
    for s in tk.itertuples():
        Z, y = tx.design(s)
        X[s.block] = Z
        mask = Z[:, 1] == 1
        y = scale(y.loc[:, y.loc[mask].std() > 0], mask)
        assert np.isfinite(y.values).all()
        v = {"Intensity": y[excluded].mean(1), "Balance": y[pair1].mean(1) - y[pair2].mean(1)}
        for k, g in blocks.items():
            j = y.columns.intersection(g.split())
            assert len(j) >= 2
            v[k] = y[j].mean(1)
        for r in catalog.itertuples():
            gl = [g for g in r.genes.split("|") if g not in excluded]
            feat = y.columns.intersection(gl)
            ok = len(feat) >= max(4, 2 * len(gl) / 3)
            v[r.short] = y[feat].mean(1) if ok else np.nan
            coverage.append([s.project, s.block, r.short, len(gl), len(feat), ok, "|".join(feat)])
        z = scale(pd.DataFrame(v), mask)
        table = pd.DataFrame(
            {
                "project": s.project,
                "source": s.block,
                "idx": s.idx,
                "disease": s.disease_id,
                "site": s.compartment,
                "unit": s.unit,
                "arm": z.index.get_level_values(0),
                "subject": z.index.get_level_values(1),
            }
        )
        data.append(pd.concat([table, z.reset_index(drop=True)], axis=1))
        expr.append(y.reset_index(drop=True))
    scores = pd.concat(data, ignore_index=True)
    genes = pd.concat(expr, ignore_index=True)
    assert scores.arm.eq("case").sum() == 1922
    scores.to_pickle(Q / "scores.pkl")
    genes.to_pickle(Q / "genes.pkl")
    pd.to_pickle(X, Q / "design.pkl")
    out(
        pd.DataFrame(
            coverage, columns="project source program eligible measured tested genes".split()
        ),
        "Tissue_features",
    )
    print(scores.shape, genes.shape, scores.groupby(["unit", "arm"]).size(), flush=True)


if __name__ == "__main__":
    run()
