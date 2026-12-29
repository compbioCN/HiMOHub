"""Donor-level replication. Per-section cross-correlation over disjoint genes and distinct positions."""

from extract import *
from scipy.spatial import cKDTree
import scipy.stats as st

labels = {
    "PF001": "Early",
    "PF004": "IFN",
    "PF011": "S100",
    "PF014": "Complement",
    "PF002": "Secretion",
    "PF019": "Matrix",
    "PF021": "Stress",
    "PF068": "Vascular",
    "PF007": "Epi stress",
    "PF085": "IDO1",
    "PF075": "OSM",
    "PF082": "Colonic",
}
together = [k for k in labels][:8]
same = [(k, k) for k in together]
targets = same + pairs


def sets(a, b):
    if a == b:
        return G[a][::2], G[b][1::2]
    return [k for k in G[a] if k not in G[b]], [k for k in G[b] if k not in G[a]]


def title(a, b):
    return labels[a] if a == b else labels[a] + " + " + labels[b]


def scale(v):
    return (v - np.nanmean(v, axis=0)) / np.maximum(1e-7, np.nanstd(v, axis=0))


def section(f):
    o = dict(np.load(f))
    xy = np.c_[o["col"], o["row"] * np.sqrt(3)] * 0.5
    umi = o["umi"]
    N = len(umi)
    assert list(o["genes"]) == genes
    vals = pd.DataFrame(np.log2(1 + o["counts"] * 10000.0 / umi[:, None]), columns=genes)
    vals = vals.dropna(axis=1)

    def score(g):
        a = [k for k in g if k in vals]
        return vals[a].mean(axis=1).values if len(a) >= len(g) * 0.8 else np.full(N, np.nan)

    base = np.c_[np.ones(N), np.log(umi), np.log(o["det"])]
    S = np.column_stack([score(gs) for a, b in targets for gs in sets(a, b)])
    X = np.column_stack([score(gs.split()) for gs in proxy])
    X = X[:, np.isfinite(X).all(0)]
    edges = cKDTree(xy).query_pairs(4.01, output_type="ndarray")
    length = np.linalg.norm(xy[edges[:, 0]] - xy[edges[:, 1]], axis=1)
    assert length.min() > 0.99
    meta = {k: str(o[k]) for k in ["src", "study", "group", "dx", "donor", "sec"]}
    if (length < 1.01).sum() < 20:
        return []
    rows = []
    maps = {}
    for mode, K in [("Depth", base), ("Adjusted", np.c_[base, X])]:
        Y = S - K @ (np.linalg.pinv(K) @ np.nan_to_num(S))
        for h in range(1, 5):
            ed = edges[(length > h - 0.99) & (length < h + 0.01)]
            if len(ed) < 20:
                continue
            i, j = ed.T
            w = np.bincount(ed.ravel(), minlength=N)
            Z = Y - (w @ Y) / w.sum()
            sd = np.sqrt(w @ np.square(Z) / w.sum())
            Z = Z / np.where(sd > 1e-8, sd, np.nan)
            if h == 1:
                maps[mode] = Z.astype(np.float32)
            W = np.zeros_like(Z)
            W[~np.isfinite(Z)] = np.nan
            graph = csr_matrix((np.ones(len(ed)), (i, j)), shape=(N, N))
            graph += graph.T
            r = ((graph @ Z[:, ::2]) * Z[:, 1::2]).sum(0) / w.sum()
            for (a, b), rho in zip(targets, r):
                rows.append(
                    dict(
                        **meta,
                        n=N,
                        edges=len(ed),
                        mode=mode,
                        h=h,
                        A=a,
                        B=b,
                        label=title(a, b),
                        r=rho,
                    )
                )
    np.savez_compressed(D / "maps" / (f.stem + ".npz"), xy=xy, **maps)
    return rows


def table(x, f):
    x.to_csv(D / (f + ".tsv"), index=False, sep="\t", float_format="%.9g")


def summary(x):
    x = np.asarray(pd.Series(x).dropna())
    if len(x) < 4:
        return {}
    lo, hi = st.t.interval(0.95, len(x) - 1, loc=x.mean(), scale=st.sem(x))
    return dict(
        n=len(x),
        mean=x.mean(),
        lo=lo,
        hi=hi,
        positive=int(sum(x > 0)),
        p=st.ttest_1samp(x, 0).pvalue,
        signed=st.wilcoxon(x, method="exact" if len(x) <= 50 else "asymptotic").pvalue,
    )


def test(t):
    a = []
    for (a1, b, lab, mode), u in t.groupby(["A", "B", "label", "mode"]):
        vk = u.pivot(index=["src", "donor", "group"], columns="h", values="r").reset_index()
        vk["diff"] = vk[1] - vk[4]
        for key, v in [("adjacent", vk[1]), ("gradient", vk["diff"])]:
            sub = vk[["src", "donor", "group"]].copy()
            sub["value"] = v
            disease = sub[sub.group.isin(["lesion", "disease"])]
            sets = [("Affected", disease.value)]
            sets.extend([(s, w.value) for s, w in disease.groupby("src")])
            wide = sub[sub.group.isin(["lesion", "reference"])].pivot(
                index=["src", "donor"], columns="group", values="value"
            )
            wide["delta"] = wide.lesion - wide.reference
            sets.extend(
                [
                    ("Skin paired", wide.delta),
                    ("Skin lesion", wide.lesion),
                    ("Skin reference", wide.reference),
                    ("Non-skin", disease[~disease.src.str.startswith("Skin")].value),
                ]
            )
            sets.extend([(s + " paired", w.delta) for s, w in wide.groupby("src")])
            for cohort, x in sets:
                ans = summary(x)
                if ans:
                    a.append(dict(mode=mode, cohort=cohort, test=key, A=a1, B=b, label=lab, **ans))
    z = pd.DataFrame(a)
    z["q"] = z.groupby(["mode", "cohort", "test"]).p.transform(st.false_discovery_control)
    z["qs"] = z.groupby(["mode", "cohort", "test"]).signed.transform(st.false_discovery_control)
    table(z, "GridTests")
    print(
        z.query(
            'mode=="Adjusted" and test=="adjacent" and cohort in ["Affected","Skin paired","Gland","Skin lesion","Non-skin","Lung"] and (q<.05 or label=="IFN")'
        )
        .drop(columns=["mode", "test", "A", "B"])
        .round(5)
        .to_string(index=False)
    )


if __name__ == "__main__":
    (D / "maps").mkdir(exist_ok=True)
    z = pd.DataFrame(sum([section(f) for f in sorted(M.glob("*.npz"))], []))
    table(z, "sections")
    v = (
        z.drop_duplicates("sec")
        .groupby(["study", "src", "group"])
        .agg(
            sections=("sec", "size"),
            subjects=("donor", "nunique"),
            spots=("n", "sum"),
            edges=("edges", "sum"),
        )
        .reset_index()
    )
    table(v, "GridScope")
    print(v.to_string(index=False))
    t = z.groupby(["src", "donor", "group", "mode", "h", "A", "B", "label"]).r.mean().reset_index()
    table(t, "donors")
    test(t)
