"""Study-by-study estimates. Persist flat, q-ordered numeric results for a lightweight web query."""

from pathlib import Path
import json, os, sqlite3, pandas as pd, numpy as np
from collections import Counter
from scipy.stats import t as tdist, false_discovery_control as bh
from multiprocessing import get_context

R = Path(__file__).resolve().parents[1]
A = R.parent
P = R / "omics"
D = P / "cache"
D.mkdir(exist_ok=True)
B = A / "program_discovery/evaluation/bulk"


def db(k):
    return sqlite3.connect(
        "file:"
        + str(
            A
            / (
                "study_harmonization/HiMOHub_atlas.sqlite"
                if k == "a"
                else "assay_comparisons/assay_comparisons.sqlite"
            )
        )
        + "?mode=ro&immutable=1",
        uri=True,
    )


def save(k, x, v):
    x = x.reset_index(drop=True)
    x = x.replace([np.inf, -np.inf], np.nan)
    if x.empty:
        return None
    z = "q" if "q" in x else "p" if "p" in x else "p_min" if "p_min" in x else "h4"
    x = x.sort_values(z, ascending=(z != "h4"), kind="stable")
    v.update(key=k, rows=len(x), fields=list(x.columns))
    if "q" in x:
        v["hits"] = int((x.q < 0.05).sum())
    v["sort"] = z
    v["top"] = str(x.iloc[0].iloc[0])
    y = {
        c: textcol(x[c]) if not pd.api.types.is_numeric_dtype(x[c]) else x[c].to_numpy() for c in x
    }
    np.savez_compressed(D / (k + ".npz"), **y)
    return v


def textcol(x):
    return np.array([str(x).encode("utf-8") for x in x.fillna("")])


def index(k, L):
    r = [v for v in L if v]
    (P / (k + ".json")).write_text(json.dumps(r, ensure_ascii=False, allow_nan=False))
    print(k, len(r), len(set(v["project"] for v in r)), sum(v["rows"] for v in r), flush=True)


def calc(s):
    name = B / "expr" / s.idx
    ids = pd.Index(name.with_suffix(".samples").read_text().splitlines())
    syms = pd.Index(name.with_suffix(".genes").read_text().splitlines())
    x = np.memmap(name.with_suffix(".f32"), dtype="<f4", mode="r", shape=(len(ids), len(syms)))
    m = meta[meta.idx == s.idx].copy()
    key = (
        "pair"
        if s.covariates == "pair"
        else "patient"
        if s.unit.endswith("aggregated")
        else "sample"
    )
    K = ["arm", key]
    u = m.drop_duplicates(K).set_index(K)
    jj = ids.get_indexer(m["sample"])
    assert min(jj) >= 0 and syms.is_unique
    mat = (
        pd.DataFrame(x[jj].astype(float), index=pd.MultiIndex.from_frame(m[K]))
        .groupby(level=[0, 1])
        .mean()
        .reindex(u.index)
    )
    y = mat.values
    g = (u.index.get_level_values(0) == "case").astype(int)
    assert len(y) == int(s.n0) + int(s.n1) and sum(g) == int(s.n1)
    X = pd.DataFrame({"constant": np.ones(len(g)), "case": g})
    for term in s.covariates.split("+"):
        if term in ["pair", "none"]:
            continue
        val = u[term].reset_index(drop=True)
        if term in ["age", "packyears"]:
            X[term] = val.astype(float)
        else:
            X = X.join(pd.get_dummies(val, prefix=term, drop_first=True))
    if s.covariates == "pair":
        W = mat.xs("case", level=0) - mat.xs("control", level=0)
        assert not W.isna().any().any()
        beta = W.mean().values
        se = W.sem().values
        df = len(W) - 1
    else:
        X = X.to_numpy(float)
        L = np.linalg.pinv(X)
        h = 1 - (L.T * X).sum(1)
        assert np.linalg.matrix_rank(X) == X.shape[1] and h.min() > 1e-6
        b = L @ y
        df = len(y) - X.shape[1]
        beta = b[1]
        se = np.sqrt((L[1] ** 2) @ np.square((y - X @ b) / h[:, None]))
    a = (se > 1e-10) & np.isfinite(se) & np.isfinite(beta)
    p = 2 * tdist.sf(np.abs(beta[a] / se[a]), df)
    w = tdist.ppf(0.975, df) * se[a]
    t = pd.DataFrame(
        dict(
            gene=syms[a],
            effect=beta[a],
            lo=beta[a] - w,
            hi=beta[a] + w,
            p=p,
            q=bh(p),
            case_mean=y[g > 0].mean(0)[a],
            reference_mean=y[g == 0].mean(0)[a],
        )
    )
    return save(
        "b" + s.idx,
        t,
        dict(
            project=s.project,
            assay="Microarray" if s.assay == "array" else "Bulk RNA",
            name=s.group1 + " vs " + s.group0,
            site=s.compartment,
            disease=s.disease_id,
            case=int(s.n1),
            ref=int(s.n0),
            unit=s.unit,
            scale="input expression scale",
            method="paired t" if s.covariates == "pair" else "OLS, HC3 · " + s.covariates,
            block=s.block,
        ),
    )


def legacy(r):
    k, r = r
    con = db(k)
    y = pd.read_sql(
        "select gene, feature,effect,lo,hi,p,fdr as q from measurement where id=?",
        con,
        params=[int(r["id"])],
    )
    con.close()
    if len(y) == 0:
        return
    z = y.p.between(0, 1)
    if z.any():
        y.loc[z, "q_recomputed"] = bh(y.p[z])
    return save(
        k + "r" + str(r["id"]),
        y,
        dict(
            project=r["project"],
            assay=r["modality"],
            name=r.get("comparison") or r["contrast"],
            site=r["tissue"],
            disease=r["disease_id"],
            case=r["n1"],
            ref=r["n0"],
            unit=r["unit"],
            scale=r["scale"],
            method="Original project model · original FDR and within-contrast BH",
            contrast=r["contrast"],
        ),
    )


def meth():
    a = db("b")
    m = (
        pd.read_sql("select * from comparison where modality='DNA_methylation'", a)
        .set_index("contrast")
        .to_dict("index")
    )
    from itertools import groupby

    # All rows in the archive were written as contiguous contrast groups. Check before indexing.
    done = set()
    L = []
    for key, rr in groupby(
        a.execute("select comparison,probe,effect,se,p,fdr from methyl_test not indexed"),
        key=lambda r: r[0],
    ):
        assert key not in done
        done.add(key)
        d = m[key]
        t = pd.DataFrame.from_records(
            rr, columns=["contrast", "probe", "effect", "se", "p", "q"]
        ).drop(columns="contrast")
        assert len(t) == int(d["tests"]), (len(t), d["tests"])
        t["q_recomputed"] = bh(t.p.to_numpy(float))
        L.append(
            save(
                "meth" + str(d["id"]),
                t,
                dict(
                    project=d["project"],
                    assay="DNA methylation",
                    name=d["comparison"],
                    site=d["tissue"],
                    disease=d["disease_id"],
                    case=d["n1"],
                    ref=d["n0"],
                    unit=d["unit"],
                    scale=d["scale"],
                    method="Project probe test and within-contrast BH",
                ),
            )
        )
        print("CpG", len(done), key, len(t), flush=True)
    assert len(done) == len(m)
    index("meth", L)


def genetics():
    src = A / "bulk_contrasts/genetic"
    L = []
    g = pd.read_table(src / "gwas.tsv.gz", keep_default_na=False, dtype={"disease_id": str})
    for pr, u in g.groupby("project"):
        r = u.iloc[0]
        t = u[
            [
                "gene",
                "chr",
                "position",
                "variant",
                "p_min",
                "n_variant_rows",
                "rows_below_5e8",
                "effect_allele",
                "other_allele",
            ]
        ].copy()
        L.append(
            save(
                "g" + pr,
                t,
                dict(
                    project="GWAS Catalog/" + pr,
                    assay="GWAS",
                    name=r.trait,
                    site="Genetic associations",
                    disease=r.disease_id,
                    method="Available locus summary by gene · minimum variant P, no gene test",
                ),
            )
        )
    for c, u in pd.read_table(src / "pqtl.tsv.gz").groupby("source"):
        L.append(
            save(
                c,
                u[["gene", "marker", "uniprot", "rs", "chr", "position", "p", "fdr", "direction"]],
                dict(
                    project="论文定量补表/"
                    + (
                        "10.1371/journal.pgen.1006565"
                        if c == "PGEN_S4"
                        else "10.1093/ecco-jcc/jjab157"
                    ),
                    assay="pQTL",
                    name=c,
                    site="Protein association",
                    disease="",
                    method="Reindexed author results",
                ),
            )
        )
    for j, (c, u) in enumerate(
        pd.read_table(src / "coloc80.tsv.gz", dtype={"disease_id": str}).groupby(
            ["disease_id", "trait", "model"]
        )
    ):
        L.append(
            save(
                "eq" + str(j),
                u[
                    [
                        "gene",
                        "ensembl",
                        "term",
                        "cell_label",
                        "nsnps",
                        "h4",
                        "gwas_p",
                        "qtl_p",
                        "gwas_lead",
                        "qtl_lead",
                    ]
                ],
                dict(
                    project="专题资源/IBDverse",
                    assay="eQTL",
                    name=c[1] + " · " + c[2],
                    site="IBDverse",
                    disease=c[0],
                    method="Author colocalization, H4 ≥ 0.80 · summary subset",
                ),
            )
        )
    index("genetics", L)


if __name__ == "__main__":
    import sys

    key = sys.argv[1]
    if key == "bulk":
        meta = pd.read_table(B / "model_units.tsv", keep_default_na=False, dtype=str)
        items = [type("Record", (), {}) for _ in ()]
        import types

        a = [
            types.SimpleNamespace(**r)
            for r in pd.read_table(B / "contexts.tsv", keep_default_na=False, dtype=str).to_dict(
                "records"
            )
        ]
        with get_context("fork").Pool(8) as pool:
            index(key, pool.map(calc, a))
    elif key == "legacy":
        T = []
        seen = set()
        for k in ["b", "a"]:
            a = db(k)
            for r in pd.read_sql("select * from comparison", a).fillna("").to_dict("records"):
                if r["modality"] in ["scRNA", "snRNA"] or (
                    k == "b" and r["modality"] == "DNA_methylation"
                ):
                    continue
                item = (r["project"], r["modality"], r["contrast"])
                if item not in seen:
                    T.append((k, r))
                    seen.add(item)
        with get_context("fork").Pool(5) as pool:
            index(key, pool.map(legacy, T))
    else:
        globals()[key]()
