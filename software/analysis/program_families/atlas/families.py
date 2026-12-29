from expand import *
import networkx as nx
from functools import lru_cache
from collections import Counter
from scipy.stats import hypergeom
from scipy.sparse import csr_matrix


def consensus(sub):
    vals = []
    for key, bg in sub.groupby("block"):
        w = Counter()
        for r in bg.itertuples():
            for j, g in enumerate(r.members.split("|")):
                w[g] += 1 / (j + 12)
        vals.append((key, [g for g, _ in w.most_common(30)]))
    votes = Counter()
    weight = Counter()
    for k, w in vals:
        votes.update(w)
        for j, g in enumerate(w):
            weight[g] += 1 / (j + 12)
    gs = sorted(votes, key=lambda g: (-votes[g], -weight[g], g))
    return [g for g in gs if votes[g] >= 2][:30]


def run():
    f = df("catalog.tsv")
    f = f[f.stability >= 0.80].reset_index(drop=True)
    gis = pd.Index(genes)
    hv = {}
    idx = []
    vv = []
    for i, r in enumerate(f.itertuples()):
        k = (r.p, r.cluster)
        if k not in hv:
            hv[k] = gis.get_indexer(np.load(file(*k))["G"])
        idx.append(hv[k])
        vv.append(gis.get_indexer(r.members.split("|")))
    assert min(np.min(vv), np.min(idx)) >= 0

    def make(j, weight=None):
        return sp.csr_matrix(
            (
                (np.ones_like(j, dtype="f") if weight is None else weight).ravel(),
                (np.repeat(np.arange(len(j)), len(j[0])), np.ravel(j)),
            ),
            shape=(len(j), len(genes)),
        )

    H = make(idx)
    A = make(vv)
    W = make(vv, np.array([np.fromstring(s, sep="|") for s in f.weights]))
    W = sp.diags(1 / np.sqrt(W.power(2).sum(1).A1)) @ W
    O = (A @ A.T).toarray().astype("i2")
    labels = f.block.factorize()[0]
    block = labels[:, None] != labels[None, :]
    n = int(block.sum() // 2)
    i, j = np.nonzero(np.triu((O >= 4) & block, 1))
    ov = O[i, j]
    print("tests", n, len(i))
    U = (A @ H.T).toarray().astype("i2")
    # both directions condition on the number of seed genes eligible in the other study's selected features
    q = np.maximum(hypergeom.sf(ov - 1, 350, 30, U[i, j]), hypergeom.sf(ov - 1, 350, 30, U[j, i]))
    order = q.argsort()
    adj = np.zeros_like(q)
    adj[order] = np.minimum.accumulate((q[order] * n / np.arange(1, len(q) + 1))[::-1])[::-1].clip(
        0, 1
    )
    sim = (W @ W.T).toarray()[i, j]
    link = pd.DataFrame(dict(i=i, j=j, overlap=ov, sim=sim, pval=q, q=adj))
    write(link, "pairs.tsv.gz")
    link.to_pickle("pair_cache.pkl")
    keep = link[(link.overlap >= 6) & (link.sim >= 0.20) & (link.q < 0.05)]
    G = nx.Graph()
    for v in keep.itertuples():
        G.add_edge(v.i, v.j, weight=v.sim**2 * v.overlap)
    part = nx.community.louvain_communities(G, weight="weight", seed=23, resolution=1.55)
    groups = []
    body = []
    folds = []
    for k, members in enumerate(sorted(part, key=lambda a: -len(a))):
        s = f.iloc[sorted(members)]
        gs = consensus(s)
        if len(gs) < 6:
            continue
        id0 = f"PF{k + 1:03d}"
        dxx = sorted({v for k1 in s.dx.astype(str) for v in k1.split("|") if v})
        skip = bool(
            any(
                re.search(
                    "^(TTTY|LINC00278|UTY$|ZFY$|TXLNGY|PRKY|USP9Y|RPS4Y|NLGN4Y|KDM5D|DDX3Y|EIF1AY)",
                    g,
                )
                for g in gs[:4]
            )
        )
        groups.append(
            [
                id0,
                len(s),
                s.block.nunique(),
                s.lineage.nunique(),
                s.cluster.nunique(),
                s.tissue.nunique(),
                len(dxx),
                ",".join(dxx),
                s.lineage.value_counts().index[0],
                s.tissue.value_counts().index[0],
                skip,
                gs[0],
                "|".join(gs),
            ]
        )
        body.append(s.assign(family=id0))
        for k1 in ["block", "dx"]:
            for test in sorted(s.block.unique()) if k1 == "block" else dxx:
                hold = (
                    s.block.eq(test)
                    if k1 == "block"
                    else s.block.isin(s[s.dx.map(lambda g: test in str(g).split("|"))].block)
                )
                if s[~hold].block.nunique() < 2:
                    continue
                ids = consensus(s[~hold])
                if len(ids) < 6:
                    continue
                score = max(len(set(ids) & set(m.split("|"))) / len(ids) for m in s[hold].members)
                folds.append(
                    [id0, k1, test, s[~hold].block.nunique(), len(ids), score, "|".join(ids)]
                )
    v = pd.DataFrame(
        groups,
        columns="family factors blocks lineages subtypes tissues diseases diagnoses main_lineage main_tissue sex_flag lead genes".split(),
    )
    write(v, "families.tsv")
    write(pd.concat(body), "membership.tsv")
    write(
        pd.DataFrame(folds, columns="family split excluded n_train k recall genes".split()),
        "family_folds.tsv",
    )
    print(
        len(f),
        len(keep),
        len(v),
        sum(v.blocks >= 3),
        sum((v.blocks >= 3) & (v.diseases >= 2) & (~v.sex_flag)),
    )


if __name__ == "__main__":
    run()
