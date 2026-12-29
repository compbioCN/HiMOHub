from exclusions import block_sets

block_dx = block_sets()
"""Recluster out of block. All local NMF fits are confined to one study stratum."""
from families import *
from multiprocessing import get_context

f = df("catalog.tsv")
f = f[f.stability >= 0.8].reset_index(drop=True)
L = pd.read_pickle("pair_cache.pkl")
dxs = set(block_dx)
A = df("families.tsv")
gset = {x.family: set(x.genes.split("|")) for x in A[A.blocks >= 3].itertuples()}


def run(task):
    split, id = task
    excluded = {id} if split == "block" else block_dx[id]
    m = f.block.isin(excluded).values
    n = ((~m).sum() ** 2 - np.square(f.block[~m].value_counts().values).sum()) // 2
    # BH denominator counts all between-study pairs. Retain unambiguously eligible edges only.
    elig = L[~m[L.i] & ~m[L.j]].sort_values("pval")
    test = np.flatnonzero(elig.pval.to_numpy() * n / np.arange(1, len(elig) + 1) < 0.05)
    elig = elig.iloc[: int(test.max() + 1) if len(test) else 0]
    elig = elig[(elig.overlap >= 6) & (elig.sim >= 0.20)]
    G = nx.Graph()
    for t in elig.sort_index().itertuples():
        G.add_edge(t.i, t.j, weight=t.sim**2 * t.overlap)
    part = nx.community.louvain_communities(G, weight="weight", seed=23, resolution=1.55)
    valid = []
    hold = f[m] if m.any() else f.iloc[:1]
    sets = [set(x.split("|")) for x in hold.members]
    for members in part:
        sub = f.iloc[sorted(members)]
        if len(sub) < 2:
            continue
        g = consensus(sub)
        if len(g) < 6:
            continue
        assert not set(sub.block) & excluded
        valid.append((set(g), len(sub), sub.block.nunique(), g))
    r = []
    for name, ref in gset.items():
        sims = [len(g & ref) / len(g | ref) for g, _, _, _ in valid]
        i = int(np.argmax(sims))
        gs, nmem, nbl, order = valid[i]
        score = [len(gs & a) / len(gs) for a in sets]
        j = int(np.argmax(score))
        r.append(
            [
                split,
                id,
                len(excluded),
                len(valid),
                name,
                sims[i],
                nmem,
                nbl,
                len(gs),
                score[j],
                hold.iloc[j].id,
                "|".join(order),
            ]
        )
    return r


if __name__ == "__main__":
    assert all(abs(r[5] - 1) < 1e-9 for r in run(("block", "__none__"))), "Refit mismatch"
    with get_context("fork").Pool(12) as pool:
        rows = pool.map(
            run,
            [("block", z) for z in sorted(f.block.unique())] + [("dx", v) for v in sorted(dxs)],
            chunksize=1,
        )
    a = pd.DataFrame(
        sum(rows, []),
        columns="split excluded omitted training_families family jaccard members blocks genes best_recall factor list".split(),
    )
    write(a, "refit.tsv")
    print(a[a.family == "PF004"].groupby("split").jaccard.describe())
