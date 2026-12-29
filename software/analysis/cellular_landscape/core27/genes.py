from members import *
from comparison import stats2, adjust

targets = {"S100A8 + S100A9": pair, "S100A8": ["S100A8"], "S100A9": ["S100A9"]}
for g in G:
    targets[g] = family(g)
    if g in G[:2]:
        targets[g + " reduced"] = [s for s in family(g) if s not in pair]
targets.update({k: [k] for k in sum([family(g) for g in G], [])})


def gene_run():
    h, x = pd.read_pickle(P / "gene_counts.pkl")
    seen = set(read(C.parent / "membership.tsv").block)
    prior = set(h.loc[h.project.str.endswith(("282122", "278330", "228421")), "block"])
    h = h.loc[(~h.block.isin(seen | prior)) & h.lineage.isin(["Epithelial", "MonoMac"])]
    x = x.loc[h.index]
    hc = h[
        ["block", "organ", "lineage", "donor", "n", "mapped", "project", "reference_class"]
    ].copy()
    mat = pd.DataFrame(
        {g: x[v].sum(axis=1, min_count=int(np.ceil(0.8 * len(v)))) for g, v in targets.items()}
    )
    scope = "Study"
    rt = []
    pub = []
    for scope in ["Study", "Matched donors", "Case", "Control"]:
        key = ["organ", "block"]
        hm = hc
        if scope != "Study":
            hm = hc[hc.donor != ""]
            if scope in ["Case", "Control"]:
                hm = hm[hm.reference_class.eq(scope.lower())]
            key += ["donor"]
        vecs = []
        counts = []
        for c in ["Epithelial", "MonoMac"]:
            y = hm[hm.lineage == c]
            groups = [y[j] for j in key]
            m = mat.loc[y.index]
            ok = m.notna()
            n = ok.mul(y.n, axis=0).groupby(groups).sum()
            depth = ok.mul(y.mapped, axis=0).groupby(groups).sum()
            val = m.groupby(groups).sum()
            vecs.append(val.where(n >= (100 if scope == "Study" else 20)) / depth)
            counts.append(val)
        q = vecs[0] / (vecs[0] + vecs[1])
        ratios = q.groupby(level=[0, 1]).mean()
        if scope != "Study":
            ratios = ratios.where(q.groupby(level=[0, 1]).count() >= 3)
        for k, r in ratios.iterrows():
            if r.iloc[:11].notna().any():
                pub.append(
                    [
                        k[0],
                        scope,
                        "|".join(sorted(h.loc[h.block.eq(k[1]), "project"].unique())),
                        *r.iloc[:11].tolist(),
                    ]
                )
        for left, right in [
            ("Gut", "Skin"),
            ("Gut", "Lung"),
            ("Lung", "Skin"),
            ("Gut", "Gingiva"),
            ("Gut", "Nose"),
        ]:
            if {left, right} - set(ratios.index.get_level_values(0)):
                continue
            l, r = ratios.loc[left], ratios.loc[right]
            exclude = l.index.intersection(r.index)
            l = l.drop(exclude)
            r = r.drop(exclude)
            for g in ratios:
                a, b = l[g].dropna().values, r[g].dropna().values
                if min(len(a), len(b)) < 3:
                    continue
                rt.append(
                    [
                        scope,
                        left,
                        right,
                        g,
                        len(a),
                        len(b),
                        a.mean(),
                        b.mean(),
                        (a > 0.5).sum(),
                        (b > 0.5).sum(),
                        *stats2(b, a),
                    ]
                )
    rows = pd.DataFrame(
        rt, columns="model first second signal n1 n2 mean1 mean2 wins1 wins2 beta lo hi p".split()
    )
    y = save(adjust(rows, ["model"]), "members")
    save(pd.DataFrame(pub, columns=["organ", "model", "projects"] + list(targets)[:11]), "weights")
    print(
        y.query('first=="Gut" and second=="Skin" and signal in @targets')
        .groupby("model")
        .head(7)
        .iloc[:, [0, 3, 4, 5, 6, 7, 8, 9, 10, 14]]
        .round(5)
        .to_string(index=False)
    )


if __name__ == "__main__":
    gene_run()
