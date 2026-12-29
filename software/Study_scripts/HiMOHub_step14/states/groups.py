from basis import *

R, S = load(str(Path.cwd() / "tissue"))
F = set(
    g["IFN"]
    + g["S100"]
    + [
        "UTY",
        "USP9Y",
        "ZFY",
        "TTTY14",
        "TBL1Y",
        "RPS4Y1",
        "DDX3Y",
        "XIST",
        "PRKY",
        "TXLNGY",
        "TSIX",
        "NLGN4Y",
        "KDM5D",
        "EIF1AY",
        "TTTY10",
        "LINC00278",
    ]
)
G = {
    r.name: [x for x in r.genes.split("|") if x not in F]
    for r in f.itertuples()
    if r.theme != "Sex linked"
}
G = {k: v for k, v in G.items() if len(v) >= 6}
K = {
    "01.01": "RA",
    "01.04": "SjD",
    "01.05": "SSc",
    "01.07": "DM",
    "01.12": "AAV",
    "02.01": "CD",
    "02.02": "UC",
    "03.01": "Asthma",
    "03.02": "COPD",
    "06.01": "PsO",
    "09.01": "Sepsis",
}
circulation = ["Blood", "PBMC", "Leukocytes"]
U = f.loc["PF009", "name"]
G2 = {
    "T lineage markers": ["CD3D", "CD3E", "CD3G", "TRBC1", "TRBC2", "CD2", "CD247", "CD7"],
    "Effector genes": ["GZMA", "GZMB", "GZMH", "PRF1", "GNLY", "CCL5", "NKG7"],
    "T markers": ["CD3D", "CD3E", "CD3G", "TRBC1", "TRBC2"],
    "T independent": ["CD4", "CD8A", "TRAC"],
}


def fetch(x, L):
    v = [k for k in L if k in x]
    if len(v) < 0.7 * len(L):
        return None
    return z(x[v].mean(1))


def build():
    ds = []
    long = []
    keep = []
    c = 0
    for idx, m in R.groupby("idx"):
        t = S.loc[m.index].dropna(axis=1)
        ff, ss = [fetch(t, g[k]) for k in ("IFN", "S100")]
        if ff is None or ss is None:
            continue
        P = m.iloc[0].to_dict()
        P["arm"] = "Blood" if P["site"] in circulation else "Local"
        P["study"] = P["project"].split("/")[-1]
        for key, w in g.items():
            P["n_" + key] = len(set(w) & set(t))
        axes = {"Load": z(ff + ss), "Balance": z(ff - ss)}
        Gf = {k: fetch(t, x) for k, x in {**G, **G2}.items()}
        Gf = {k: v for k, v in Gf.items() if v is not None}
        pts = pd.DataFrame({**axes, "IFN": ff, "S100": ss, **Gf})
        pts.insert(0, "idx", idx)
        keep.append(pts)
        scores = {"IFN + S100": {"Both": corr(ff, ss, P["df"] - 1)}}
        D = Gf.get("T lineage markers")
        if D is not None and "Effector genes" in Gf:
            r = z(res(D[:, None], Gf["Effector genes"]))
            if np.isfinite(r).all():
                Gf["T-adjusted effector"] = r
        for k, v in Gf.items():
            scores[k] = {
                axis: corr(a, v, P["df"] - 1) for axis, a in {**axes, "IFN": ff, "S100": ss}.items()
            }
            if k == "T-adjusted effector":
                scores[k] = {
                    axis: corr(res(D[:, None], a), v, P["df"] - 2)
                    for axis, a in {**axes, "IFN": ff, "S100": ss}.items()
                }
        ds.append(P)
        for k, h in scores.items():
            for axis, y in h.items():
                long.append(
                    dict(**{a: d for a, d in P.items() if a != "df"}, program=k, axis=axis, **y)
                )
    ds = pd.DataFrame(ds).sort_values(["n", "idx"], ascending=[False, True])
    ds["select"] = ~ds.block.duplicated()
    D = tab("scope", ds)
    r = tab("within", pd.DataFrame(long).loc[lambda x: x.idx.isin(D[D.select].idx)])
    tab("patient_scores", pd.concat(keep))
    return r


def group(d):
    long = []
    pairs = []
    lookup = {}
    for (prog, k), x in d.groupby(["program", "axis"]):
        s = x.groupby(["dx", "arm"]).r.mean().unstack().dropna()
        if len(s) < 6:
            continue
        b = s.Blood.values
        l = s.Local.values
        delta = l - b
        v = st.ttest_1samp(delta, 0)
        ci = v.confidence_interval()
        P = np.array(
            [[(1 if u >> j & 1 else -1) for j in range(len(s))] for u in range(2 ** len(s))]
        )
        p = np.mean(np.abs(P @ delta) >= np.abs(delta.sum()) - 1e-9)
        x = x[x.dx.isin(s.index)]
        row = dict(
            program=prog,
            axis=k,
            ndx=len(s),
            n=x.n.sum(),
            sources=len(x),
            blood=b.mean(),
            local=l.mean(),
            delta=delta.mean(),
            lo=ci.low,
            hi=ci.high,
            p=v.pvalue,
            permutation=p,
            n_positive=(delta > 0).sum(),
            fraction=np.mean(delta > 0),
        )
        h = s.copy()
        h["delta"] = delta
        h["program"] = prog
        h["axis"] = k
        pairs.append(h.reset_index())
        long.append(row)
    w = tab("site_pairs", pd.concat(pairs, ignore_index=True))
    x = pd.DataFrame(long)
    x["group"] = x.program.map(
        lambda t: "Anchors"
        if t == "IFN + S100"
        else "Components"
        if t in G2 or t == "T-adjusted effector"
        else "Other programs"
    )
    for k in ["p", "permutation"]:
        x["q_" + k] = x.groupby("group")[k].transform(st.false_discovery_control)
    x = tab("summary", x.sort_values("p"))
    print(
        x.head(15)[
            ["program", "axis", "ndx", "blood", "local", "delta", "p", "q_p", "q_permutation"]
        ]
        .round(5)
        .to_string(index=False)
    )
    print(
        x[
            x.program.isin(
                [U, "Effector genes", "T-adjusted effector", "T lineage markers", "IFN + S100"]
            )
        ][["program", "axis", "ndx", "blood", "local", "delta", "p", "q_p", "q_permutation"]]
        .round(5)
        .to_string(index=False)
    )
    print(w[(w.program == U) & (w.axis == "Load")])


if __name__ == "__main__":
    group(build())
