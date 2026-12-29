from regional import *
import sys

sys.path.insert(0, str(R / "program_catalog/discovery"))
import transfer as tx
from multiprocessing import Pool
from types import SimpleNamespace

M = rd(W / "convergence/public/Bulk_pairs.tsv").drop_duplicates("block")
blocks = {
    "M": "TYROBP FCER1G CSF1R AIF1 LST1",
    "T": "TRAC CD3D CD3E CD2",
    "F": "DCN LUM COL1A1 COL3A1",
    "E": "KRT8 KRT18 KRT19 EPCAM",
}
tx.genes = sorted(set(tx.genes + excluded + " ".join(blocks.values()).split()))
tk = tx.plans[tx.plans.idx.isin(M.idx.astype(str))]
assert (
    len(tk) == 35
    and not tk.project.str.contains("GSE100833|GSE201827|GSE151052|GSE153015|GSE32591").any()
)


def fit(s):
    D, y = tx.design(s)
    mask = D[:, 1] == 1
    y = y.loc[mask]
    y = z(y.loc[:, y.std() > 0])
    v = pd.DataFrame(
        {"Intensity": y[excluded].mean(1), "Balance": y[pair1].mean(1) - y[pair2].mean(1)}
    )
    for k, g in blocks.items():
        j = y.columns.intersection(g.split())
        if len(j) >= 2:
            v[k] = y[j].mean(1)
    allgenes = set(" ".join(blocks.values()).split())
    X = z(v)
    metrics = []
    for adj in ["Base", "Lineages"]:
        if adj == "Lineages" and len(v.columns) < 6:
            continue
        design = np.column_stack(
            (X if adj != "Base" else X.iloc[:, :2], np.delete(D[mask], 1, axis=1))
        )
        mat = []
        labels = []
        for r in catalog.itertuples():
            genes = [
                g
                for g in r.genes.split("|")
                if g not in excluded and (adj == "Base" or g not in allgenes)
            ]
            gl = y.columns.intersection(genes)
            if len(gl) < max(4, 2 * len(genes) / 3):
                continue
            mat.append(z(y[gl].mean(1)))
            labels.append(r.short)
        b = np.linalg.lstsq(design, np.asarray(mat).T, rcond=None)[0]
        for name, a, h in zip(labels, *b[:2]):
            metrics.append(
                [s.project, s.block, s.disease_id, s.compartment, s.unit, len(y), adj, name, a, h]
            )
    return metrics


if __name__ == "__main__":
    with Pool(4) as pool:
        res = pool.map(fit, [SimpleNamespace(**d) for d in tk.to_dict("records")])
    d = pd.DataFrame(
        [r for l in res for r in l],
        columns="project source disease site unit n model program Intensity Balance".split(),
    )
    assert np.isfinite(d[["Intensity", "Balance"]]).all().all()
    out(d, "Tissue_studies")
    rows = []
    for (model, k), g in d.groupby(["model", "program"]):
        if len(g) < 6:
            continue
        for a in ["Intensity", "Balance"]:
            t = st.ttest_1samp(g[a], 0)
            lo, hi = t.confidence_interval()
            rows.append(
                [model, k, a, len(g), g.disease.nunique(), g.n.sum(), g[a].mean(), lo, hi, t.pvalue]
            )
    z0 = pd.DataFrame(
        rows, columns="model program axis studies diseases observations beta lo hi p".split()
    )
    z0["q"] = z0.groupby("model").p.transform(adjusted)
    out(z0, "Across_studies")
    a = rd(P / "Regional_recurrence.tsv").query("required==2 and q<.05")
    print(
        z0[z0.model == "Lineages"]
        .merge(a[["program", "axis"]], on=["program", "axis"])
        .round(4)
        .to_string(index=False)
    )
