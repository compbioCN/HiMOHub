"""Run from this directory with the Step 30 Python dependencies."""

from inventory import *
import scipy.stats as st, scipy.sparse as ss
import itertools, sqlite3, multiprocessing as mp
from contextlib import closing

programs = json.load(open(P / "refs/reference47.json"))["programs"]
names = [p["name"] for p in programs]
assert len(names) == len(set(names)) == 85
gene_sets = [set(p["genes"]) for p in programs]
outside = set().union(*gene_sets)
A = pd.read_table(M / "methyl/autosome.tsv", keep_default_na=False).set_index("probe")
A["bin"] = A.chr37 * 1000000 + (A.pos37 - 1) // 1000
A["tss"] = A.region.eq("TSS") & A.symbol.ne("") & ~A.symbol.str.contains(r"\|")
A["cgi"] = A.island.eq("Island").astype(int)
SRC = W / "HiMOHub_step46/omics/data"


def design(z, g, extra=False):
    a = np.c_[np.ones(len(z)), z.arm.astype(int).to_numpy()]
    for k in g.adjust.split("+"):
        if k == "none":
            continue
        v = z[k] if k in z else z.batch
        b = (
            v.to_numpy(float)[:, None]
            if k == "age"
            else pd.get_dummies(v, drop_first=True, dtype=float).to_numpy()
        )
        a = np.c_[a, b - b.mean(axis=0)]
    assert np.linalg.matrix_rank(a) == a.shape[1] and len(a) - a.shape[1] == int(g.df), (
        g.contrast,
        a.shape,
        g.df,
    )
    if extra and g.project == "GSE104471":
        v = z.source_name
        for b in [v.str[:10], v.str[11:14], v.str[14:]]:
            a = np.c_[a, pd.get_dummies(b, drop_first=True, dtype=float).values]
        assert np.linalg.matrix_rank(a) == a.shape[1]
    return a


def fit(X, y):
    assert np.isfinite(y).all() and np.linalg.matrix_rank(X) == X.shape[1]
    df = X.shape[0] - X.shape[1]
    B = np.linalg.pinv(X) @ y
    b = B[1]
    se = np.sqrt(np.square(y - X @ B).sum(axis=0) / df * np.linalg.inv(X.T @ X)[1, 1])
    return (
        b,
        se,
        b - st.t.ppf(0.975, df) * se,
        b + st.t.ppf(0.975, df) * se,
        2 * st.t.sf(np.abs(np.divide(b, se, out=np.full_like(b, np.nan), where=se > 0)), df),
        df,
    )


def load(g):
    t = matfor(g).iloc[0]
    key = t.key
    f = MX / key
    cols = pd.Index(json.load(open(f / "info.json"))["labels"])
    probes = pd.Index((f / "names.txt").read_text().splitlines())
    u = np.load(f / "matrix.npy", mmap_mode="r")
    z = d[d.contrast == g.contrast].copy()
    z = z.merge(
        meta[["project", "sample_id", "title", "source_name"]],
        left_on=["project", "sample"],
        right_on=["project", "sample_id"],
        validate="one_to_one",
    )
    ci = cols.get_indexer(z["sample"])
    assert ci.min() >= 0 and len(ci) == int(g.n1) + int(g.n0)
    r = pd.read_table(
        M / g.folder / "models" / (g.contrast + ".tsv.gz"), usecols=["probe", "effect"]
    ).set_index("probe")
    assert len(r) == int(g.tested)
    a = A.loc[r.index].copy()
    a["size"] = a.groupby("bin").bin.transform("size")
    bins = a[a["size"] >= 3].bin.nunique()
    path = SRC / ("methylation_" + g.contrast + ".db")
    with closing(
        sqlite3.connect(path.resolve().as_uri() + "?mode=ro&immutable=1", uri=True)
    ) as conn:
        actual, sig = conn.execute("select count(*),sum(q<0.05) from results").fetchone()
    assert actual == bins
    a = a[a.tss & (a["size"] >= 3)]
    ri = probes.get_indexer(a.index)
    assert ri.min() >= 0
    y = u[ri[:, None], ci].astype(float)
    X = design(z, g)
    err = np.abs((np.linalg.pinv(X)[1] @ y.T) - r.effect.loc[a.index]).max()
    assert err < 0.00001, (g.contrast, err)
    info = dict(
        key=key,
        gse=g.project,
        contrast=g.contrast,
        tissue=g.tissue,
        case=g.case_label,
        reference=g.ref_label,
        scale=g.scale,
        adjust=g.adjust,
        n_case=int(g.n1),
        n_ref=int(g.n0),
        tested=int(g.tested),
        bins=bins,
        bins_fdr05=sig,
        promoter_cpg=len(a),
        promoter_genes=a.symbol.nunique(),
        max_effect_error=err,
    )
    return info, z, pd.DataFrame(y, index=a.index), g


def project(Y):
    # gene means over autosomal TSS probes within 1-kb regions eligible for the original tests
    ann = A.loc[Y.index]
    genes, lookup = np.unique(ann.symbol, return_inverse=True)
    n = np.bincount(lookup)
    Wg = ss.csr_matrix(
        (1 / n[lookup], (lookup, np.arange(len(lookup)))), shape=(len(genes), len(ann))
    )
    y = Wg @ Y.to_numpy()
    cgi = Wg @ ann.cgi.to_numpy()
    # strata on probe coverage and CpG island fraction. No gene in any of the 85 sets is eligible as control.
    strata = np.digitize(n, [2, 3, 5, 9, 17]) * 10 + np.digitize(
        cgi, [0.000001, 0.33334, 0.66667, 0.999999]
    )
    bg = ~np.isin(genes, list(outside))
    sizes = np.bincount(strata[bg], minlength=max(strata) + 1)
    idx = np.where(bg)[0]
    Wbg = ss.csr_matrix(
        (1 / sizes[strata[idx]], (strata[idx], idx)), shape=(len(sizes), len(genes))
    )
    centered = y - (Wbg @ y)[strata]
    w = np.array([np.isin(genes, list(gs)) & (sizes[strata] >= 5) for gs in gene_sets], float)
    m = w.sum(axis=1).astype(int)
    eligible = m >= np.maximum(5, np.ceil(np.array([len(gs) for gs in gene_sets]) * 0.5))
    w /= np.maximum(1, m)[:, None]
    return (
        (w @ centered).T,
        (w @ y).T,
        pd.DataFrame(
            dict(
                program=names,
                covered_genes=m,
                eligible=eligible,
                total_genes=list(map(len, gene_sets)),
                genes=["|".join(genes[v > 0]) for v in w],
                n_background=[int(sizes[np.unique(strata[v > 0])].sum()) for v in w],
                n_probes=[int(n[v > 0].sum()) for v in w],
            )
        ),
        pd.DataFrame(centered.T, columns=genes),
    )


def stats(info, X, y, raw, program):
    result = program.copy()
    for k, v in info.items():
        result[k] = v
    b, se, lo, hi, p, df = fit(X, y)
    result["raw_effect"] = np.linalg.pinv(X)[1] @ raw
    result["background_effect"] = result["raw_effect"] - b
    for k, v in zip(["effect", "se", "ci_low", "ci_high", "p", "df"], (b, se, lo, hi, p, df)):
        result[k] = v
    result.loc[~program.eligible, ["p", "effect", "se", "ci_low", "ci_high"]] = np.nan
    return result


def one(contrast):
    g = next(g for g in s.itertuples() if g.contrast == contrast)
    info, z, Y, g = load(g)
    y, raw, program, genevals = project(Y)
    r = stats(info, design(z, g), y, raw, program)
    if g.project == "GSE104471":
        ext = stats(info, design(z, g, extra=True), y, raw, program)
        for k in ["effect", "p"]:
            r["chip_row_col_" + k] = ext[k]
    print(contrast, "ok", info["bins"], int(program.eligible.sum()), flush=True)
    return info, r


def corrected(df):
    ok = df.eligible & df.p.notna()
    df.loc[ok, "q"] = st.false_discovery_control(df.loc[ok, "p"].values)
    return df


def write(frame, name):
    frame.to_csv(name + ".tsv", sep="\t", index=False, float_format="%.10g")


if __name__ == "__main__":
    with mp.get_context("fork").Pool(5) as pool:
        rows = pool.map(one, list(s.contrast), chunksize=1)
    ix = pd.DataFrame([x[0] for x in rows])
    write(ix, "materials")
    df = corrected(pd.concat([x[1] for x in rows], ignore_index=True))
    write(df, "programs")
    print(len(df), df.eligible.sum(), (df.q < 0.05).sum(), ix.bins.sum(), flush=True)
