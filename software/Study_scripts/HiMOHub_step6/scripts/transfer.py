from base import *
from scipy.stats import hypergeom

P = {p["program"]: p for p in read("atlas/programs.tsv")}
G = {k: p["top30"].split("|") for k, p in P.items()}
old = {p["program"]: set(p["symbols"].split()) for p in read("scripts/programs.tsv")}
legacy = set.union(*old.values())
ref = {
    r["id"]: r
    for f in ("sc_models", "sc_secondary_models")
    for r in read("reference/" + f + ".tsv")
}


def annotate():
    H = defaultdict(dict)
    for z in read("atlas/loadings.tsv.gz"):
        H[z["program"]][z["gene"]] = float(z["loading"])
    rows = []
    for a, b in itertools.combinations(P, 2):
        if a[:2] == b[:2] or P[a]["lineage"] != P[b]["lineage"]:
            continue
        common = set(H[a]) & set(H[b])
        u = common & set(G[a])
        v = common & set(G[b])
        # Both panels use the same donors in IR vs IM. Overlap is descriptive.
        rows.append(
            dict(
                a=a,
                b=b,
                shared_hvg=len(common),
                n_a=len(u),
                n_b=len(v),
                overlap=len(u & v),
                shared="|".join(sorted(u & v)),
                cosine=sum(H[a][i] * H[b][i] for i in sorted(common)),
                p=hypergeom.sf(len(u & v) - 1, len(common), len(u), len(v)) if common else 1,
            )
        )
    adjust(rows)
    for r in rows:
        r["match"] = int(r["overlap"] >= 8 and r["q"] < 0.05)
    save("atlas/matches.tsv", rows)
    annotations = []
    epi = set("AGR2 EPCAM KRT19 KRT8 KRT18 KRT20 ALDOB SI FABP1 LGALS4 MUC2 FABP2 TSPAN8".split())
    for a in P:
        hits = [z for z in rows if z["match"] and z["b"] == a and z["a"].startswith("IR_")]
        o = set(G[a]) & legacy
        annotations.append(
            dict(
                program=a,
                leaders=" / ".join(G[a][:3]),
                reference_match="|".join(z["a"] for z in hits),
                shared_with_ref="|".join(str(z["overlap"]) for z in hits),
                previous_genes="|".join(sorted(o)),
                n_previous=len(o),
                flag="epithelial_carryover_possible"
                if P[a]["lineage"] != "Epithelial" and len(set(G[a]) & epi) >= 3
                else "",
            )
        )
    save("atlas/annotations.tsv", annotations)


def design(r, m, lib):
    a = matrix(m, r["adjust"])
    case = np.array([z["arm"] == "case" for z in m], float)
    c = np.array([int(z["cells"]) for z in m])
    frac = c / np.array([z["retained"] for z in m])
    odds = np.log((c + 0.5) / (np.array([z["retained"] for z in m]) - c + 0.5))
    X = np.c_[a[:, 0], case, a[:, 1:]]
    return X, np.c_[X, np.log(lib), odds], case.astype(bool), frac


def fit(X):
    # HC3 plus exact leave-one-out influence
    J = np.linalg.pinv(X)
    h = (X * J.T).sum(1)
    df = len(X) - np.linalg.matrix_rank(X)
    sing = h > 1 - 1e-7
    # Singleton covariate strata have zero treatment contrast weight. Check deletion invariance.
    if np.any(sing):
        if np.any(abs(J[1, sing]) > 1.0e-8) or not np.allclose(
            np.linalg.pinv(X[~sing])[1], J[1, ~sing]
        ):
            return None
        h[sing] = 0
    if df < 3 or not np.allclose((J @ X)[1], np.eye(X.shape[1])[1]):
        return None

    def calc(y):
        b = J @ y
        u = (y - X @ b) * J[1] / (1 - h)
        se = np.linalg.norm(u)
        d = t.ppf(0.975, df) * se
        return dict(
            beta=b[1],
            lo=b[1] - d,
            hi=b[1] + d,
            se=se,
            p=2 * t.sf(abs(b[1] / se), df) if se > 0 else 1,
            loo_min=b[1] - max(u),
            loo_max=b[1] - min(u),
        )

    return calc


def apply():
    shared = set.intersection(
        *(
            set(unique([r["symbol"] for r in read(locate(j) / "features.tsv.gz")]))
            for (j,) in group(main, "contrast")
        )
    )
    save("atlas/background.tsv", ({"gene": x} for x in sorted(shared)))
    scores = []
    effects = []
    audit = []
    unique_scores = []
    for (job,) in group(main, "contrast"):
        print(job, flush=True)
        for r, m, g, X, lib in get(job):
            j = r["id"]
            lin = r["lineage"]
            names = [x for x in G if P[x]["lineage"] == lin]
            d = {x: i for i, x in enumerate(g)}
            idx = sorted({d[x] for k in names for x in G[k] if x in d})
            back = np.array([d[x] for x in sorted(shared)])
            L = np.log2(1 + 1e6 * X / lib[:, None])
            # Empirical percentile with midranks against exactly the same symbol list, including zeros.
            R = np.empty((len(m), len(g)))
            for i, z in enumerate(X):
                base = np.sort(z[back])
                R[i] = (
                    50
                    * (
                        np.searchsorted(base, z, side="left")
                        + np.searchsorted(base, z, side="right")
                    )
                    / len(base)
                )
            A, Z, case, frac = design(r, m, lib)
            test = fit(A)
            sens = fit(Z)
            B = np.linalg.pinv(A)[1]
            coef = B @ R
            bins = np.minimum(19, (rankdata(L.mean(0)) * 20 / len(g)).astype(int)) * 5 + np.minimum(
                4, ((X > 0).mean(0) * 5).astype(int)
            )
            detect = (X > 0).mean(0) >= 0.2
            for k in names:
                ids = [d[x] for x in G[k] if x in d]
                ii = [d[x] for x in G[k] if x in shared]
                keep = [i for i in ids if g[i] not in legacy]
                scope = (
                    "activity"
                    if job == "CD_activity"
                    else "same_study_subset"
                    if job == "CD_ileum"
                    else "discovery"
                    if job == P[k]["train_job"]
                    else "external"
                )
                row = dict(
                    program=k,
                    id=j,
                    contrast=job,
                    disease_id=r["disease_id"],
                    lineage=lin,
                    organ=r["organ"] or "gut",
                    scope=scope,
                    reference_class=ref[j]["reference_class"],
                    n1=r["n1"],
                    n0=r["n0"],
                    mapped=len(ids),
                    detected=sum(detect[ids]),
                    common=len(ii),
                    adjust=r["adjust"],
                    singleton=int(np.sum((A * np.linalg.pinv(A).T).sum(1) > 1 - 1e-7)),
                )
                status = (
                    "few_mapped"
                    if len(ids) < 24
                    else "low_signal"
                    if row["detected"] < 15
                    else "leverage"
                    if test is None
                    else "ok"
                )
                audit.append(
                    dict(
                        **row,
                        status=status,
                        missing="|".join(x for x in G[k] if x not in d),
                        low="|".join(g[i] for i in ids if not detect[i]),
                    )
                )
                if status != "ok":
                    continue
                y = R[:, ids].mean(1)
                u = R[:, keep].mean(1)
                v = L[:, ids].mean(1)
                for i, x in enumerate(m):
                    scores.append(
                        dict(
                            program=k,
                            id=j,
                            contrast=job,
                            donor=x["donor"],
                            arm=x["arm"],
                            score=y[i],
                            logcpm=v[i],
                            no_legacy=u[i],
                            common_score=R[i, ii].mean(),
                            fraction=frac[i],
                            cells=x["cells"],
                            umi=x["umi"],
                        )
                    )
                if lin in ["T", "MonoMac"] and r["main"] == "1" and scope == "external":
                    opposite = "T" if lin == "MonoMac" else "MonoMac"
                    for alt in G:
                        if alt[:2] != k[:2] or P[alt]["lineage"] != opposite:
                            continue
                        keep_i = [z for z in ids if g[z] not in G[alt]]
                        vec = R[:, keep_i].mean(1)
                        unique_scores.extend(
                            dict(
                                program=k,
                                excluded=alt,
                                contrast=job,
                                donor=x["donor"],
                                score=vec[i],
                                genes=len(keep_i),
                            )
                            for i, x in enumerate(m)
                        )
                res = test(y)
                aux = sens(y) if sens else {}
                rng = np.random.default_rng(seed(k + "|" + j))
                rnd = np.zeros(2000)
                excluded = np.isin(np.arange(len(g)), ids)
                for b, n in Counter(bins[ids]).items():
                    pool = coef[(bins == b) & ~excluded]
                    if not len(pool):
                        pool = coef[(bins == b)]
                    rnd += rng.choice(pool, (n, len(rnd))).sum(0) / len(ids)
                alt = (coef[ids].sum() - coef[ids]) / (len(ids) - 1)
                effects.append(
                    dict(
                        **row,
                        mean1=y[case].mean(),
                        mean0=y[~case].mean(),
                        **res,
                        adj_beta=aux.get("beta", ""),
                        adj_p=aux.get("p", ""),
                        log_beta=B @ v,
                        fixed_beta=B @ R[:, ii].mean(1),
                        no_legacy_beta=B @ u,
                        no_legacy_p=test(u)["p"],
                        gene_min=min(alt),
                        gene_max=max(alt),
                        p_random=(1 + np.sum(abs(rnd) >= abs(res["beta"]))) / (1 + len(rnd)),
                    )
                )
    for family, a in group(effects, "scope").items():
        adjust(a)
    save("atlas/eligibility.tsv", audit)
    save("atlas/effects.tsv", effects)
    save("atlas/scores.tsv.gz", scores)
    save("atlas/exclusive.tsv.gz", unique_scores)


if __name__ == "__main__":
    annotate()
    apply()
