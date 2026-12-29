"""Verify the consensus program membership and calculate source-balanced expression for the program plates."""

from pathlib import Path
from collections import Counter
import numpy as np, pandas as pd, json
from namebook import df as names
from scipy.stats import zscore

P = Path(__file__).resolve().parent
R = P.parent
up = R.parent / "program_families/atlas"
U = R / "portal/explorer"


def write(d, f):
    d.to_csv(P / (f + ".tsv"), sep="\t", index=False, float_format="%.9g")


def verify_graph(factors, pairs, membership):
    """Replay Louvain on the published cross-source edges, then check assignments."""
    import networkx as nx
    from scipy.stats import false_discovery_control

    stable = factors.loc[factors.stability >= 0.8].reset_index(drop=True)
    sizes = stable.block.value_counts().to_numpy()
    total = (len(stable) ** 2 - sizes @ sizes) // 2
    assert total == 12116403
    # Only pairs with >=4 overlaps are stored. All other tests have P=1.
    q = np.minimum(1, false_discovery_control(pairs.pval) * total / len(pairs))
    np.testing.assert_allclose(q, pairs.q, rtol=2e-7, atol=1e-14)
    keep = pairs.loc[(pairs.overlap >= 6) & (pairs.sim >= 0.20) & (q < 0.05)]
    graph = nx.Graph()
    for edge in keep.itertuples():
        graph.add_edge(edge.i, edge.j, weight=edge.sim**2 * edge.overlap)
    communities = nx.community.louvain_communities(graph, weight="weight", seed=23, resolution=1.55)
    assert len(keep) == 19944 and len(communities) == 85
    for j, nodes in enumerate(sorted(communities, key=lambda group: -len(group)), start=1):
        expected = membership[membership.family == f"PF{j:03d}"]
        actual = stable.iloc[sorted(nodes)]
        for column in ["id", "block", "members"]:
            assert actual[column].tolist() == expected[column].tolist(), (j, column)
    print(
        f"Verified {total:,} tests, {len(keep):,} edges and {len(membership):,} factor memberships."
    )


def verify_names():
    """Match source votes, ranked genes and final display names to the bulk replay."""
    catalog = pd.read_table(R.parent / "cellular_landscape/landscape/catalog.tsv")
    original = names.set_index("signature")[["name", "short", "genes"]].sort_index()
    original.loc["PF036", ["name", "short"]] = ["CHI3L2-associated response", "CHI3L2 response"]
    final = catalog.set_index("signature")[["name", "short", "genes"]].sort_index()
    pd.testing.assert_frame_equal(original, final)
    genes = pd.read_table(P / "genes.tsv")
    genes["family"] = genes.signature.map(final.name)
    genes["short"] = genes.signature.map(final.short)
    reference = pd.read_table(R.parent.parent / "Bulk_module_replay/programs.tsv.gz")
    columns = ["family", "short", "rank", "gene", "votes", "sources"]

    def ordered(frame):
        return frame[columns].sort_values(["family", "rank"]).reset_index(drop=True)

    pd.testing.assert_frame_equal(ordered(genes), ordered(reference))
    assert len(genes) == 1370 and genes.gene.nunique() == 1132
    print("Verified 85 program labels, 1,370 ranked memberships and 1,132 distinct genes.")


def consensus(verify=False):
    d = pd.read_table(up / "membership.tsv", dtype={"dx": str})
    catalog = pd.read_table(
        up / "catalog.tsv" if (up / "catalog.tsv").is_file() else up / "catalog.tsv.gz"
    )
    elig = pd.read_table(up / "eligibility.tsv")
    ranks = pd.read_table(up / "grid.tsv")
    pairs = pd.read_table(up / "pairs.tsv.gz")
    f = pd.read_table(up / "families.tsv")
    if verify:
        verify_graph(catalog, pairs, d)
    m = catalog[catalog.stability >= 0.8]
    kept = pairs[(pairs.overlap >= 6) & (pairs.sim >= 0.20) & (pairs.q < 0.05)]
    assert m.id.is_unique and set(d.id) <= set(m.id)
    assert len(d) == f.factors.sum() and len(d) == d.id.nunique()
    L = []
    Z = []
    for fam, s in d.groupby("family"):
        votes = Counter()
        weight = Counter()
        for k, t in s.groupby("block"):
            scores = Counter()
            for z in t.itertuples():
                for j, g in enumerate(z.members.split("|")):
                    scores[g] += 1 / (12 + j)
            gs = [g for g, _ in scores.most_common(30)]
            votes.update(gs)
            for j, g in enumerate(gs):
                weight[g] += 1 / (12 + j)
                Z.append([fam, k, g, j + 1])
        gs = sorted(votes, key=lambda g: (-votes[g], -weight[g], g))
        gs = [g for g in gs if votes[g] >= 2][:30]
        ar = names.loc[names.signature == fam].iloc[0]
        assert gs == ar.genes.split("|"), (fam, gs, ar.genes)
        for j, g in enumerate(gs):
            L.append([fam, ar["name"], j + 1, g, votes[g], s.block.nunique(), weight[g], len(s)])
    write(
        pd.DataFrame(
            L, columns="signature name rank gene votes sources rank_weight factors".split()
        ),
        "genes",
    )
    write(pd.DataFrame(Z, columns="signature source gene order".split()), "votes")
    fit = catalog.drop_duplicates(["p", "cluster"])
    write(fit.groupby(["lineage", "k"]).size().rename("count").reset_index(), "ranks")
    data = dict(
        projects=catalog.project.nunique(),
        strata=catalog.p.nunique(),
        blocks=catalog.block.nunique(),
        fits=len(fit),
        n_lineages=fit[~fit.cluster.str.contains("[.]")].cluster.nunique(),
        n_clusters=fit[fit.cluster.str.contains("[.]")].cluster.nunique(),
        ranks=len(ranks),
        factors=len(catalog),
        stable=len(m),
        pairs=len(kept),
        assigned=len(d),
        families=len(f),
        genes=len(L),
        unique_genes=len(set(x[3] for x in L)),
        tested=int(((f.blocks >= 3) & ~f.sex_flag).sum()),
    )
    print(data)
    write(pd.DataFrame([data]), "inventory")
    write(
        f.merge(
            names[["signature", "name", "short", "theme"]], left_on="family", right_on="signature"
        )
        .drop(columns="signature")
        .sort_values("name"),
        "families",
    )
    return sorted(set(x[3] for x in L))


def express(syms):
    genes = pd.read_table(U / "genes.tsv", keep_default_na=False).gene.to_list()
    ids = [genes.index(s) for s in syms]
    meta = pd.read_table(U / "groups.tsv")
    x = pd.read_csv(
        up / "foundation/all_sample_strata.tsv.gz", sep="\t", usecols=["project", "block", "n"]
    )
    assert x.n.sum() == 23031807 and x.groupby("project").block.nunique().max() == 1
    mm = np.load(U / "mean.npy", mmap_mode="r")[ids]
    nn = np.load(U / "measured.npy", mmap_mode="r")[ids]
    meta = meta[meta.project.notna()].copy()
    meta["source"] = meta.project.map(x.drop_duplicates("project").set_index("project").block)
    assert meta.profiles.sum() == 23031807 and meta.source.nunique() == 240
    assert not meta.source.isna().any()
    val = pd.DataFrame(mm[:, meta.index].T, columns=syms, dtype=float)
    val = val.where(nn[:, meta.index].T >= 30)
    p = val.groupby(meta.project)
    sd = p.transform("std")
    z = (val - p.transform("mean")).div(sd.where(sd > 1e-6)).where(p.transform("count") >= 3)
    z = z.groupby([meta.source, meta.lineage]).mean()
    z2 = z.groupby("lineage").mean()
    n = z.groupby("lineage").count()
    write(z2.reset_index(), "localization")
    write(n.reset_index(), "localization_n")
    print(z2.shape, n.min().min(), n.max().max())


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument(
        "--consensus-only",
        action="store_true",
        help="Write program votes from the aggregate tables only.",
    )
    mode.add_argument(
        "--verify",
        action="store_true",
        help="Replay the graph, votes and final naming with aggregate data in a temporary directory.",
    )
    options = parser.parse_args()
    if options.verify:
        from tempfile import TemporaryDirectory

        with TemporaryDirectory() as temp:
            P = Path(temp)
            consensus(verify=True)
            verify_names()
    else:
        syms = consensus()
        if not options.consensus_only:
            express(syms)
