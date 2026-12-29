from scores import *
from functools import reduce
from collections import defaultdict

focus = names[:2]
overlap = gene_sets[0] & gene_sets[1]
assert overlap == {"ANKRD22"}


def summarize(i, z, Y, g):
    y, raw, p, gv = project(Y)
    X = design(z, g, extra=True)
    r = {**i, "eligible": bool(p.eligible.iloc[:2].all())}
    ab = []
    for k, v in enumerate(focus):
        keep = [j for j in p.genes.iloc[k].split("|") if j and j not in overlap]
        r["IFN_genes" if k == 0 else "S100_genes"] = len(keep)
        ab.append(gv[keep].mean(axis=1).values)
    r["eligible"] &= min(r["IFN_genes"], r["S100_genes"]) >= 15
    if r["eligible"]:
        diff = ab[0] - ab[1]
        b = fit(X, np.stack([diff, *ab], axis=1))
        r.update(dict(zip(["effect", "se", "ci_low", "ci_high", "p"], [v[0] for v in b[:5]])))
        r.update(ifn=b[0][1], s100=b[0][2])
    return r


def one2(contrast):
    g = next(g for g in s.itertuples() if g.contrast == contrast)
    return summarize(*load(g))


def all_shift():
    with mp.get_context("fork").Pool(4) as pool:
        rows = pool.map(one2, list(s.contrast), chunksize=1)
    df = corrected(pd.DataFrame(rows))
    write(df, "ifn_vs_s100")


def interactions(gs):
    ids = {
        "GSE104471": lambda q: q.title.str.split("_").str[0],
        "GSE110607": lambda q: q.title.str.split("_").str[0],
        "GSE84743": lambda q: q.title.str.split("_").str[0],
        "GSE164468": lambda q: q.title.str.split("_").str[:2].str.join("_"),
    }
    samples = []
    tags = []
    arrays = []
    for g in s[s.project == gs].itertuples():
        i, z, Y, g = load(g)
        z.index = ids[gs](z)
        assert z.index.is_unique
        Y.columns = z.index
        samples.append(z)
        tags.append(g.tissue)
        arrays.append(Y)
    subject = sorted(reduce(set.intersection, [set(q.index) for q in samples]))
    if gs == "GSE110607":
        subject = [k for k in subject if k not in {"14a", "14b"}]
    probes = sorted(reduce(set.intersection, [set(q.index) for q in arrays]))
    z = samples[0].loc[subject]
    q2 = samples[1].loc[subject]
    for q in samples[1:]:
        assert z[["arm", "sex", "age", "pair"]].equals(
            q.loc[subject, ["arm", "sex", "age", "pair"]]
        )
        if gs == "GSE104471":
            assert z.source_name.str[-6:].equals(q.loc[subject].source_name.str[-6:])
    if gs == "GSE164468":
        assert len(subject) == 8
        X = np.c_[np.ones(len(z)), z.arm.astype(float)]
    elif gs == "GSE110607":
        X = np.c_[
            np.ones(len(z)),
            z.arm.astype(float),
            pd.get_dummies(z.pair, drop_first=True, dtype=float).values,
        ]
    else:
        X = design(z, g, extra=True)
    qs = [project(q.loc[probes, subject]) for q in arrays]
    out = []
    for u, v in itertools.combinations(range(len(qs)), 2):
        a, b = qs[u], qs[v]
        f = dict(
            gse=gs,
            context_1=tags[u],
            context_2=tags[v],
            case=g.case_label if gs != "GSE164468" else "RA",
            reference=g.ref_label if gs != "GSE164468" else "OA",
            n_case=(z.arm == "1").sum(),
            n_ref=(z.arm == "0").sum(),
            scale=g.scale,
            adjustment="age+sex+chip+row+column" if gs == "GSE104471" else g.adjust,
            shared_probes=len(probes),
        )
        r = stats(f, X, a[0] - b[0], a[1] - b[1], a[2])
        r["effect1"] = np.linalg.pinv(X)[1] @ a[0]
        r["effect2"] = np.linalg.pinv(X)[1] @ b[0]
        out.append(r)
    return pd.concat(out, ignore_index=True)


def pairing():
    with mp.get_context("fork").Pool(4) as pool:
        rows = pool.map(interactions, ["GSE104471", "GSE84743", "GSE164468", "GSE110607"])
    df = corrected(pd.concat(rows, ignore_index=True))
    write(df, "matched_interactions")
    print(
        df[df.program.isin(focus)][
            ["gse", "program", "context_1", "context_2", "effect", "p", "q"]
        ].to_string(index=False)
    )


if __name__ == "__main__":
    pairing()
    all_shift()
