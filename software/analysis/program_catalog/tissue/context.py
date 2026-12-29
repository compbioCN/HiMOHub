from source import *

B = base / "program_discovery/evaluation/bulk"
plans = read(B / "contexts.tsv", dtype=str, keep_default_na=False)
meta = read(B / "model_units.tsv", dtype=str, keep_default_na=False)
fa = load("families").query("blocks>=3 and sex_flag==False")
gene_sets = {k: v.split("|") for k, v in zip(fa.family, fa.genes)}


def analyze(gene_sets, stem, designs):
    fits = []
    for s in designs.itertuples():
        file = B / "expr" / s.idx
        ids = pd.Index(file.with_suffix(".samples").read_text().splitlines())
        symbols = pd.Index(file.with_suffix(".genes").read_text().splitlines())
        assert ids.is_unique and symbols.is_unique
        expr = np.memmap(
            file.with_suffix(".f32"), dtype="<f4", mode="r", shape=(len(ids), len(symbols))
        )
        candidates = sorted(set.union(*map(set, gene_sets.values())) & set(symbols))
        m = meta[meta.idx == s.idx].copy()
        key = (
            "pair"
            if s.covariates == "pair"
            else "patient"
            if s.unit.endswith("aggregated")
            else "sample"
        )
        m["subject"] = m[key]
        K = ["arm", "subject"]
        u = m.drop_duplicates(K).set_index(K)
        sampleidx = ids.get_indexer(m["sample"])
        assert min(sampleidx) >= 0
        tiny = pd.DataFrame(
            expr[np.ix_(sampleidx, symbols.get_indexer(candidates))],
            index=pd.MultiIndex.from_frame(m[K]),
            columns=candidates,
            dtype=float,
        )
        a = tiny.groupby(level=[0, 1]).mean().reindex(u.index)
        std = a.std()
        a = (a - a.mean()).divide(std)
        a = a.loc[:, std.gt(1e-6) & np.isfinite(std)]
        assert len(u) == int(s.n0) + int(s.n1)
        g = np.array(u.index.get_level_values(0) == "case", int)
        assert g.sum() == int(s.n1)
        design = pd.DataFrame({"constant": np.ones(len(g)), "case": g})
        for term in s.covariates.split("+"):
            if term in ["none", "pair"]:
                continue
            raw = u[term].reset_index(drop=True)
            if term in ["age", "packyears"]:
                design[term] = raw.astype(float)
            else:
                design = design.join(pd.get_dummies(raw, drop_first=True, prefix=term))
        X = design.to_numpy(dtype="f8")
        A = np.linalg.pinv(X)
        residual = 1 - np.diag(X @ A)
        if np.linalg.matrix_rank(X) < X.shape[1] or residual.min() < 1e-6:
            continue
        for pf, gs in gene_sets.items():
            ww = [h for h in gs if h in a.columns]
            if len(ww) < len(gs) * 0.8:
                continue
            z = a[ww].mean(axis=1)
            z = z / z.std()
            if s.covariates == "pair":
                zz = z.unstack("arm")
                delta = zz["case"] - zz["control"]
                beta = delta.mean()
                sem = delta.sem()
                df = len(delta) - 1
            else:
                coef = A @ z.to_numpy()
                err = (z.to_numpy() - X @ coef) / residual
                modelcov = (A * err) @ (A * err).T
                beta = coef[1]
                sem = np.sqrt(modelcov[1, 1])
                df = len(z) - len(coef)
            width = st.t.ppf(0.975, df) * sem
            fits.append(
                dict(
                    family=pf,
                    project=s.project,
                    idx=s.idx,
                    assay=s.assay,
                    block=s.block,
                    dx=s.disease_id,
                    name=s.disease,
                    site=s.compartment,
                    features=len(ww),
                    size=len(u),
                    case=int(g.sum()),
                    ref=len(u) - int(g.sum()),
                    effect=beta,
                    lo=beta - width,
                    hi=beta + width,
                    p=2 * st.t.sf(abs(beta / sem), df),
                )
            )
    fits = pd.DataFrame(fits)
    k = ["family", "dx", "name", "site"]
    z = fits.sort_values(["size", "idx"], ascending=[False, True]).drop_duplicates(k + ["block"])
    fits["in_model"] = fits.index.isin(z.index)
    save(bh(fits), stem)
    r = []
    for (pf, dx, dxname, site), y in z.groupby(k):
        n = len(y)
        if n < 2:
            continue
        # partial conjunction for replication in at least two sources, allowing either direction
        pos = np.where(y.effect > 0, y.p / 2, 1 - y.p / 2)
        up = np.sort(pos)[1]
        down = np.sort(np.where(y.effect < 0, y.p / 2, 1 - y.p / 2))[1]
        p = min(1, 2 * (n - 1) * min(up, down))
        r.append(
            [
                pf,
                dx,
                dxname,
                site,
                n,
                int(y["case"].sum()),
                int(y.ref.sum()),
                y.effect.mean(),
                np.sign(down - up),
                p,
            ]
        )
    u = bh(pd.DataFrame(r, columns=k + ["n", "case", "ref", "mean", "direction", "p"]))
    save(u, stem + "_joint")
    print("fits", len(fits), fits.project.nunique(), len(u))
    return u


if __name__ == "__main__":
    u = analyze(gene_sets, "transfers", plans)
    print(u[u.family.isin(["PF003", "PF004", "PF011"]) & (u.q < 0.05)].to_string(index=False))
    print(u[(u.q < 0.05) & (u.site == "Gingiva")].to_string(index=False))
