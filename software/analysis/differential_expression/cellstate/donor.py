"""Compute per-donor ULM scores on pseudobulk expression, then fit donor-level differential scores."""

from common import *
from tf import R
import pandas as pd, sys, multiprocessing as mp
from scipy import stats, sparse
import traceback

source = HERE.parent / "differential"
discovery_models = HERE.parents[1] / "program_discovery" / "discovery" / "models"
workdir = HERE / "models"
workdir.mkdir(exist_ok=True)


def table(f):
    return pd.read_table(f, dtype=str, keep_default_na=False)


def save(t, path):
    t.to_csv(path, sep="\t", index=False, float_format="%.11g")


def fit(r):
    from types import SimpleNamespace

    r = SimpleNamespace(**r)
    base = workdir / r.key
    fout = Path(str(base) + ".tsv")
    if fout.exists() and "--resume" in sys.argv:
        return len(table(fout))
    orig = r.is_discovery == "True"
    folder = discovery_models if orig else source / "matrices" / r.cid
    key = r.key if orig else r.cluster

    def file(s):
        return folder / (key + "." + s)

    ids = table(file("donors"))
    if orig:
        X = table(file("design")).values.astype("d")
        case = X[:, 1]
        assert np.all((ids.dx != "Ref") == case)
    else:
        case = ids.group.values.astype("d")
        X = np.column_stack([np.ones(len(case)), case])
        if r.paired == "1":
            X = np.column_stack([X, pd.get_dummies(ids.donor, drop_first=True).values.astype("d")])
    paired = r.paired == "1"
    assert int(case.sum()) == int(r.n_case) and int((1 - case).sum()) == int(r.n_ref)
    assert ids.donor.nunique() == (len(case) // 2 if paired else len(case))
    if paired:
        assert np.all(ids.groupby("donor").group.nunique() == 2)
    df = X.shape[0] - X.shape[1]
    assert df >= 3 and np.linalg.matrix_rank(X) == X.shape[1]
    g = table(file("gene") if orig else folder / "genes.tsv").gene.values
    y = np.fromfile(file("bin"), dtype="<i4").reshape(len(case), len(g))
    assert np.all(y >= 0)
    library = y.sum(1)
    assert np.all(library > 0)
    # Filter on expression without reference to outcome. Keep the same background across donors.
    eligible = ((y >= 2) & (y * 1e6 >= library[:, None])).sum(0) >= max(
        3, int(min(case.sum(), (1 - case).sum()) * 0.5)
    )
    g = g[eligible]
    z = np.log2(1 + y[:, eligible] * 1.0e6 / library[:, None])
    z -= z.mean(0)
    # Soft variance regularization avoids prioritizing targets that are nearly constant.
    z /= np.sqrt(z.var(axis=0, ddof=1) + 0.25)
    z -= z.mean(1)[:, None]
    mag = np.linalg.norm(z, axis=1)
    if np.any(mag < 1e-6) or len(g) < 100:
        return 0
    gi0 = {v: j for j, v in enumerate(g)}
    tfs = []
    hits = []
    sizes = []
    bg = []
    for tf, lst in sorted(R.items()):
        edges = [(gi0[k], d) for k, d, c in lst if k in gi0 and tf != k]
        if len(edges) < max(5, len(lst) * 0.15):
            continue
        hits.extend((len(tfs), j, d) for j, d in edges)
        tfs.append(tf)
        sizes.append(len(edges))
        bg.append(len(lst))
    if not tfs:
        return 0
    a, b, c = np.asarray(hits).T
    w = sparse.csr_matrix((c.astype("d"), (a, b)), shape=(len(tfs), len(g)))
    den = np.sqrt(np.asarray(sizes) - (w.sum(1).A1 ** 2 / len(g)))
    rho = np.clip((w @ z.T).T / mag[:, None] / den, -0.999999, 0.999999)
    scores = rho * np.sqrt((len(g) - 2) / (1 - rho**2))
    # Fit the original case-control design or a donor-blocked paired model to donor scores.
    M = np.linalg.pinv(X)
    coef = M @ scores
    se = np.sqrt(np.sum((scores - X @ coef) ** 2, axis=0) / df * np.dot(M[1], M[1]))
    eff = coef[1]
    tt = eff / np.maximum(se, 1.0e-12)
    p = stats.t.sf(abs(tt), df) * 2
    ci = stats.t.ppf(0.975, df) * se
    out = pd.DataFrame(
        dict(
            tf=tfs,
            targets=sizes,
            regulon=bg,
            genes=len(g),
            effect=eff,
            se=se,
            df=df,
            lo=eff - ci,
            hi=eff + ci,
            p=p,
            case_mean=scores[case == 1].mean(0),
            ref_mean=scores[case == 0].mean(0),
        )
    )
    out = out[np.isfinite(out.p) & (out.se > 1.0e-10)].copy()
    if len(out) == 0:
        return 0
    out["q"] = stats.false_discovery_control(out.p)
    assert np.isfinite(scores).all()
    np.savez_compressed(str(base) + ".npz", tf=np.array(tfs), score=scores, X=X, case=case)
    save(out, Path(str(fout) + ".part"))
    os.replace(str(fout) + ".part", fout)
    return len(out)


def merge(records, results):
    labels = (
        table(HERE.parents[1] / "reference_atlas" / "release" / "lineages.tsv")
        .set_index("lineage")
        .label.to_dict()
    )
    labels["Total"] = "All named profiles"
    for data in subtitles:
        for v in data["subtypes"]:
            labels[v["key"]] = v["label"]
    records = records.copy()
    records["label"] = records.cluster.map(labels)
    assert records.label.notna().all()
    records["tests"] = results
    save(records, HERE / "donor_models.tsv")
    collect = []
    for r in records.itertuples():
        if not r.tests:
            continue
        q = pd.read_table(workdir / (r.key + ".tsv"))
        q["key"] = r.key
        collect.append(q)
    full = pd.concat(collect, ignore_index=True)
    full["q_all"] = stats.false_discovery_control(full.p)
    full = full.merge(records, on="key", validate="many_to_one")
    full["paired"] = full.paired.astype(int)
    for c in ["id", "n_case", "n_ref", "profiles"]:
        full[c] = full[c].astype(int)
    full.sort_values(["id", "p", "cid", "cluster", "tf"], inplace=True)
    save(full, HERE / "donor_effects.tsv.gz")
    keep = [
        "cid",
        "cluster",
        "label",
        "case",
        "ref",
        "n_case",
        "n_ref",
        "profiles",
        "tissue",
        "mode",
        "site",
        "paired",
        "evidence",
        "tf",
        "targets",
        "regulon",
        "effect",
        "lo",
        "hi",
        "p",
        "q",
        "q_all",
        "case_mean",
        "ref_mean",
        "key",
    ]
    for i, d in full.groupby("id"):
        counts = dict(
            tests=len(d),
            models=d.key.nunique(),
            contrasts=d.cid.nunique(),
            factors=d.tf.nunique(),
            hits=int((d.q < 0.05).sum()),
            global_hits=int((d.q_all < 0.05).sum()),
        )
        cts = (
            d[["cid", "case", "ref", "tissue", "mode", "site", "paired"]]
            .drop_duplicates()
            .sort_values("cid")
            .to_dict("records")
        )
        for j in cts:
            j["clusters"] = (
                d.loc[d.cid == j["cid"], ["cluster", "label"]]
                .drop_duplicates()
                .sort_values("cluster")
                .to_dict("records")
            )
        # Retain table on disk as delimited data, never send donor IDs or donor-level scores to the web service.
        path = target(i)
        save(d[keep], path / "effects.tsv.tmp")
        os.replace(path / "effects.tsv.tmp", path / "effects.tsv")
        dump(dict(**counts, menu=cts), path / "effects.json")
    res = dict(
        projects=full.id.nunique(),
        tests=len(full),
        models=full.key.nunique(),
        contrasts=full.cid.nunique(),
        hits=int((full.q < 0.05).sum()),
        global_hits=int((full.q_all < 0.05).sum()),
        attempts=len(records),
    )
    print(res, flush=True)
    dump(res, DATA / "effects.json")


if __name__ == "__main__":
    models = table(source / "primary_de.tsv")
    if "--expanded" in sys.argv:
        extra = table(source / "extra_models.tsv")
        extra["is_discovery"] = "False"
        models = pd.concat([models, extra], ignore_index=True)
    spec = pd.concat(
        [table(source / f) for f in ("primary.tsv", "new.tsv")], ignore_index=True
    ).rename(columns={"key": "cid"})
    models = models[
        ["key", "cid", "cluster", "n_case", "n_ref", "profiles", "paired", "is_discovery"]
    ].merge(
        spec.drop(columns=["n_case", "n_ref", "profiles", "paired", "is_discovery"]),
        on="cid",
        validate="many_to_one",
    )
    assert models.key.is_unique
    print("Starting", len(models), flush=True)
    with mp.Pool(4, maxtasksperchild=20) as pool:
        results = []
        for j, n in enumerate(pool.imap(fit, models.to_dict("records"))):
            results.append(n)
            if j % 100 == 99:
                print(j + 1, sum(results), flush=True)
    merge(models, results)
