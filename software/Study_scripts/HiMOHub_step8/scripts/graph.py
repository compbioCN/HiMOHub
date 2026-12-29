from assign import *
import pickle

corrections = {(v["project"], v["label"]): v["proposed"] for v in read("names/conflicts.tsv")}
modefix = {v["file_id"]: v["mode"] for v in read("technical/resolved_mode.tsv")}


def adj(df):
    df = df.copy()
    for (p, l), q in corrections.items():
        ix = (df.project == p) & (df.label == l)
        if not np.any(ix):
            continue
        if q == "Other":
            df.loc[ix, "lineage"] = "Other"
            df.loc[ix, "anchor"] = False
        else:
            df.loc[ix, "lineage"] = q
            df.loc[ix, "predict"] = q
            df.loc[ix, "anchor"] = True
    df.loc[df["mode"] == "unknown", "mode"] = "cell"
    return df


def calc(a):
    g = base / a
    g.mkdir(exist_ok=True)
    if a == "Global":
        j = np.arange(len(D))
        mod = dict(np.load(base / "global.npz"))
        pc = P
    else:
        j = np.where(D.lineage.values == a)[0]
        if len(j) < 40 or a == "Other":
            return
        y = X[j]
        mod, pc = pca(
            y,
            D.block.values[j],
            min(1700, max(140, int(len(j) * 0.9))),
            min(31, max(7, int(np.sqrt(len(j))))),
            panels[a],
        )
    d = D.iloc[j].reset_index(drop=True)
    z = d.lineage.values
    xx, corr = correct(pc, d, z)
    Z = unit(xx)
    print(a, "pca", len(j), time.ctime(), flush=True)
    if a == "Global":
        metrics = dict(raw=qc_metric(pc, d, z), integrated=qc_metric(xx, d, z))
        (g / "qc.json").write_text(json.dumps(metrics))
    np.savez(g / "model.npz", **mod, Z=Z, j=j)
    pickle.dump(corr, open(g / "adjust.pkl", "wb"))
    Z.tofile(g / "Z.bin")
    cmd = ["Rscript", "scripts/graph.R", str(g), str(len(j)), str(Z.shape[1]), a]
    with open(g / "graph.log", "w") as f:
        subprocess.run(
            cmd,
            stdout=f,
            stderr=f,
            check=True,
            env={
                **os.environ,
                "R_DEFAULT_PACKAGES": "datasets,utils,grDevices,graphics,stats,methods",
            },
        )
    print(a, "graph finished", time.ctime(), flush=True)


if __name__ == "__main__":
    X = sp.load_npz(base / "fit.npz")
    P = np.load(base / "pc0.npy")
    D = adj(pd.read_pickle(base / "assigned.pkl"))
    ok = np.ones(len(D), bool)
    for u, j in D.groupby("unit").indices.items():
        ok[j] = np.isin(D.pos.values[j], np.load(cache(u) / "final.npy"))
    ok &= ~D.label.str.match(
        r"^(?:multiplet|doublet|doublets|multiplets)(?:_|\b)", case=False, na=False
    ).to_numpy()
    print("graph reference", sum(ok), flush=True)
    if not ok.all():
        D = D[ok].reset_index(drop=True)
        X = X[ok]
        P = P[ok]
        D.to_pickle(base / "assigned.pkl")
        np.save(base / "pc0", P)
        sp.save_npz(base / "fit.npz", X, compressed=False)
    with mp.get_context("fork").Pool(16) as t:
        t.map(calc, ["Global"] + list(D.lineage.value_counts().index), chunksize=1)
