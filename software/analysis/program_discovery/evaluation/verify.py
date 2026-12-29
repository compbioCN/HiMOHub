"""Reanalyse GSE193174 with Ct duplicates, and check bulk module effects independently via statsmodels."""

from pathlib import Path
import numpy as np, pandas as pd, gzip, csv, os, hashlib
import statsmodels.api as sm
from scipy.stats import t, ttest_ind, false_discovery_control as bh

BASE = Path(__file__).resolve().parent
ROOT = BASE.parents[1]
os.chdir(BASE)


def write(df, out):
    df.to_csv(BASE / "bulk" / (out + ".tsv"), sep="\t", index=False)


def qpcr():
    m = pd.read_csv(ROOT / "source_registry/tables/manifest.tsv", sep="\t", dtype=str)
    for i in m[m.projects.str.contains("GSE193174", na=False)].itertuples():
        with gzip.open(i.path, "rt") as fi:
            rows = list(csv.reader(fi, delimiter="\t"))
        if "series_matrix" in i.name:
            ser = rows
        else:
            raw = rows
    names = [s.split(", ")[1] for s in ser[25][1:]]
    print("SIDs match", names == raw[3][2::2], names == raw[3][3::2])
    assert names == raw[3][2::2] == raw[3][3::2]
    assert [r[0].strip() for r in raw[4:]] == [r[0] for r in ser[66:107]]
    genes = pd.Index([r[1].upper().strip() for r in raw[4:]])
    group = np.array(ser[34][1:]) == "disease state: SLE"
    assert group.sum() == 81
    a = (
        pd.DataFrame(raw[4:])
        .iloc[:, 2:]
        .apply(pd.to_numeric, errors="coerce")
        .to_numpy()
        .reshape(len(genes), -1, 2)
    )
    a[a >= 999] = np.nan
    d = pd.DataFrame(ser[66:107]).iloc[:, 1:].astype(float).to_numpy()
    print("bounds", np.nanmin(a), np.nanmax(a))
    tmean = a.mean(2)
    hc = genes.get_indexer(["ACTB", "B2M", "GAPDH"])
    delta = tmean - np.prod(tmean[hc], axis=0) ** (1 / 3)
    print("MAD quantiles", np.nanquantile(abs(delta - d), [0, 0.1, 0.5, 0.9, 0.99, 1]))
    w = pd.read_csv("bulk/weights.tsv", sep="\t").query("module=='0102_Blood_06'").set_index("gene")
    selected = genes.intersection(w.index)
    print("Shared", len(selected))
    rows = []
    tests = []
    for i, (gene, ci) in enumerate(zip(genes, a)):
        for j, gsm in enumerate(ser[26][1:]):
            rows.append(
                dict(
                    gene=gene,
                    accession=gsm,
                    arm="SLE" if group[j] else "control",
                    a=ci[j, 0],
                    b=ci[j, 1],
                    source_dCt=d[i, j],
                    dCt=delta[i, j],
                )
            )
        if gene not in selected:
            continue
        z = -delta[i]
        ct = z[group & np.isfinite(z)]
        ht = z[(~group) & np.isfinite(z)]
        stat = ttest_ind(ct, ht, equal_var=False)
        conf = stat.confidence_interval()
        tests.append(
            dict(
                gene=gene,
                n1=len(ct),
                n0=len(ht),
                effect=ct.mean() - ht.mean(),
                lo=conf.low,
                hi=conf.high,
                p=stat.pvalue,
                reference=-(d[i, group].mean() - d[i, ~group].mean()),
            )
        )
    test = pd.DataFrame(tests)
    test["q"] = bh(test.p)
    write(test, "qpcr")
    write(pd.DataFrame(rows), "duplicates")
    print(test)


def bulk_check():
    from modules import load, C, dig

    E = pd.read_csv("effects.tsv", sep="\t", dtype={"idx": str})
    S = pd.read_csv("scores.tsv", sep="\t", dtype={"idx": str})
    rows = []
    for i, gp in E.groupby("idx"):
        _, m, _, D, _, _ = load(i)
        prev = S.loc[S.idx == i].pivot(index=["unit_id", "arm"], columns="module", values="score")
        ids = [(x["unit_id"], x["arm"]) for x in m]
        X = prev.loc[ids]
        for v in gp.itertuples():
            mod = sm.OLS(X[v.module].values, D).fit()
            if C[i].covariates == "pair":
                tab = X[v.module].unstack()
                y = tab["case"] - tab["control"]
                mod = sm.OLS(y.values, np.ones((len(y), 1))).fit()
                pos = 0
            else:
                mod = mod.get_robustcov_results(cov_type="HC3", use_t=True)
                pos = 1
            low, high = mod.conf_int()[pos]
            rows.append(
                dict(
                    idx=i,
                    module=v.module,
                    project=v.project,
                    effect=mod.params[pos],
                    lo=low,
                    hi=high,
                    p=mod.pvalues[pos],
                    de=abs(v.effect - mod.params[pos]),
                    dl=abs(v.lo - low),
                    dh=abs(v.hi - high),
                    dp=abs(v.p - mod.pvalues[pos]),
                )
            )
    out = pd.DataFrame(rows)
    print(out[["de", "dl", "dh", "dp"]].max())
    write(out, "replication")


if __name__ == "__main__":
    qpcr()
    bulk_check()
