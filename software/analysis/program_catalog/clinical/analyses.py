"""Derive paired cell, tissue and serum associations and test atlas programs in three skin studies."""

from pathlib import Path
import sys
from functools import reduce
import numpy as np, pandas as pd, scipy.stats as ss, scipy.sparse as sp
from statsmodels.stats.multitest import multipletests
import statsmodels.api as sm

here = Path(__file__).resolve().parent
top = here.parents[1]
prev = top / "program_families/clinical"
atlas = prev.parent / "atlas"
src = top / "program_discovery/clinical/derived"
data = here / "data"


def read(p):
    return pd.read_csv(p, sep="\t")


def save(t, k):
    t.to_csv(data / (k + ".tsv"), index=False, sep="\t", float_format="%.10g")


def rd(k):
    return read(prev / "data" / (k + ".tsv"))


def get(k):
    return read(src / (k + ".tsv"))


def fdr(p):
    return ss.false_discovery_control(np.nan_to_num(p, nan=1))


def joint(p, q, a, b):
    return np.where(a * b > 0, np.maximum(p, q), 1.0)


fam = read(atlas / "families.tsv").query("blocks >= 3 and not sex_flag")
names = dict(zip(fam.family, fam.lead))
gene_sets = {r.family: r.genes.split("|") for r in fam.itertuples()}
assert len(fam) == 37


def ibdome():
    sys.path.insert(0, str(prev))
    import pf030 as pf

    with pf.closing(
        pf.sqlite3.connect(pf.source().as_uri() + "?mode=ro&immutable=1", uri=True)
    ) as db:
        ids, u = pf.cohort(db)
        mp = (
            read(top / "reference_atlas/core/ensembl.tsv")
            .drop_duplicates("gene", keep=False)
            .set_index("gene")
            .id
        )
        source_map = dict(db.execute("select ensg,hgnc_symbol from genes"))
        keep = {
            mp[g]: g
            for g in sorted(set(sum(gene_sets.values(), [])))
            if g in mp.index and source_map.get(mp[g]) == g
        }
        sql = (
            "select gene_id,tpm from data_rnaseq where sample_id=? and gene_id in ("
            + ",".join("?" * len(keep))
            + ")"
        )
        Y = pd.DataFrame(
            [{keep[k]: np.log2(1 + v) for k, v in db.execute(sql, [i, *keep])} for i in ids]
        )
    u = u.copy()
    cov = []
    for k, v in gene_sets.items():
        incl = [g for g in v if g in Y and Y[g].notna().all()]
        cov.append([k, len(incl), len(v), "|".join(incl)])
        if len(incl) >= 0.8 * len(v):
            u[k] = Y[incl].mean(1)
    save(pd.DataFrame(cov, columns=["program", "detected", "defined", "genes"]), "ibdome_mapping")
    assert np.allclose(u.PF030, rd("pf030_sites").PF030)
    u["index_visit"] = u.site_idx.isin(rd("index_site").site_idx)
    save(u.drop(columns=["person", "day"]), "ibdome_scores")
    rows = []
    for dx, g in u.loc[u.index_visit].groupby("dx"):
        for k in gene_sets:
            if k not in g:
                continue
            x = pf.fit(g, "index", k, ["IPSS"])
            x["serum"] = ss.spearmanr(g[k], g.IPSS).statistic
            for c, h in g.groupby("center"):
                x[c] = ss.spearmanr(h[k], h.pathology).statistic
            rows.append(x)
    fit = pd.DataFrame(rows)
    fit["q"] = fdr(fit.p)
    save(fit, "ibdome_fit")
    a, b = [fit.query("dx==@d").set_index("feature") for d in ["CD", "UC"]]
    v = a[["beta", "rho", "p", "serum"]].join(
        b[["beta", "rho", "p", "serum"]], lsuffix="_CD", rsuffix="_UC"
    )
    for p, beta, suff in [("rho_p", "rho", "rho"), ("p", "beta", "adj")]:
        w = joint(a[p], b[p], a[beta], b[beta])
        v["p_" + suff] = w
        v["q_" + suff] = fdr(w)
    v["lead"] = v.index.map(names)
    save(v.reset_index(), "ibdome_shared")
    print("IBDome", v.sort_values("q_adj").head(11).round(3).to_string())


def verse():
    block = "sc_1fd70461a2174d4bbc87"
    mat = read(atlas / "fold_genes.tsv").query("split=='source' and excluded==@block")
    gs = {
        r.program: [j for j in r.genes.split("|") if j not in {"TTTY14", "USP9Y", "UTY", "ZFY"}]
        for r in mat.itertuples()
    }
    print(len(gs))
    s = read(atlas / "foundation/strata_clinical.tsv.gz")
    s = s.loc[
        (s.block == block)
        & (s.reference_class == "case")
        & (s.disease == "Crohn disease")
        & (s.tissue.isin(["blood", "ileum"]))
        & s.donor.notna()
    ]
    s = s[s.donor.isin(s.groupby("donor").tissue.nunique().loc[lambda a: a == 2].index)]
    t = read(atlas / "foundation/all_rows_lineage.tsv.gz")
    t = s[["uid", "donor", "inflammation", "tissue", "project"]].merge(t, on="uid")
    print(len(s), s.donor.nunique(), t.n.sum())
    assert s.donor.nunique() == 88 and t.n.sum() == 661433
    genes = read(atlas / "cells/genes.tsv").gene
    units = read(top / "reference_atlas/release/units.tsv")
    mc = sp.load_npz(atlas / "cells/measured.npz").tocsr()
    avail = set(genes[mc[units.index[units.unit.isin(s.unit)]].toarray().all(0)])
    gs["IFN"] = "ISG15 MX1 IFIT1 IFIT2 IFIT3 OAS1 OAS2 RSAD2 IFI44L IFI6".split()
    genesets = {
        k: [g for g in v if g in avail]
        for k, v in gs.items()
        if len(v) >= 6 and len(set(v) & avail) >= 0.8 * len(v)
    }
    save(
        pd.DataFrame([[k, "|".join(v)] for k, v in genesets.items()], columns=["program", "genes"]),
        "verse_sets",
    )
    arr = sorted(set(sum(genesets.values(), [])))
    y = np.zeros((len(t), len(arr)))
    for name, z in t.groupby("unit"):
        X = sp.load_npz(atlas / "foundation/by_class" / f"{name}.npz")
        y[z.index] = X[z.unit_row.to_numpy()][:, pd.Index(genes).get_indexer(arr)].toarray()
    raw = pd.concat([t, pd.DataFrame(y, columns=arr)], axis=1)
    raw = raw[raw.lineage.isin(["MonoMac", "T", "Epithelial"])].copy()
    tab = raw.groupby(["donor", "tissue", "lineage"])[["mapped", "n", *arr]].sum()
    cpm = np.log2(1 + tab[arr].mul(1e6 / tab.mapped, axis=0))
    scores = pd.DataFrame({k: cpm[v].mean(1) for k, v in genesets.items()})
    score = scores.join(tab[["n", "mapped"]]).unstack(["lineage", "tissue"])
    score.columns = ["_".join(k) for k in score]
    order = ["MonoMac_blood", "T_blood", "MonoMac_ileum", "T_ileum", "Epithelial_ileum"]
    u = score[
        (score[["n_" + k for k in order]] >= 20).all(1)
        & (score[["mapped_" + k for k in order]] >= 1e4).all(1)
    ]
    v = get("verse")
    print(len(u), len(v))
    assert len(u) == 84
    for z in order:
        print("IFN agreement", z, ss.spearmanr(u["IFN_" + z], v["IFN_" + z]).statistic)
    assert all(np.array_equal(u["n_" + z], v["size_" + z]) for z in order)
    u = u.reset_index(drop=True).join(v[["row", "status", "accession", "same"]])
    save(u, "verse_folds")
    rows = []
    for k in genesets:
        for i in order[:2]:
            for j in order[2:]:
                x, y = [u[k + "_" + q] for q in [i, j]]
                C = sm.add_constant(
                    pd.DataFrame(
                        {
                            "n1": np.log2(u["n_" + i]),
                            "n2": np.log2(u["n_" + j]),
                            "total1": np.log2(u["mapped_" + i]),
                            "total2": np.log2(u["mapped_" + j]),
                            "inflamed": u.status.eq("inflamed").astype(int),
                            "accession": u.accession.astype(int),
                        }
                    )
                )
                C = C.join(pd.get_dummies(u.accession.astype(str), dtype=float).iloc[:, 1:])
                C = C.drop(columns="accession")
                a, b = [sm.OLS(w.rank(), C).fit().resid for w in [x, y]]
                m = sm.OLS(ss.zscore(y.rank()), C.assign(x=ss.zscore(x.rank()))).fit(
                    cov_type="HC3", use_t=True
                )
                rows.append(
                    [
                        k,
                        names.get(k, "IFN"),
                        i,
                        j,
                        *ss.spearmanr(x, y),
                        ss.pearsonr(a, b).statistic,
                        m.params.x,
                        *m.conf_int().loc["x"],
                        m.pvalues.x,
                    ]
                )
    t = pd.DataFrame(
        rows, columns="program lead blood ileum rho p rho_partial beta lo hi p_adj".split()
    )
    t["q"] = fdr(t.p)
    t["q_adj"] = fdr(t.p_adj)
    save(t, "verse_link")
    print(t.query("q_adj<.05").sort_values("q_adj").head(18).round(3).to_string())


if __name__ == "__main__":
    for fn in sys.argv[1:]:
        globals()[fn]()
