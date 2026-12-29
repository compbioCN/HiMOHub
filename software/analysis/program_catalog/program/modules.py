"""Exploratory weighted communities for positive cross-diagnosis links."""

from helpers import *
import networkx as nx

z = df("cross_network").query("q < .05 and sign==1").sort_values("edge")
g = nx.Graph()
for k in z.itertuples():
    g.add_edge(*k.edge.split("__"), weight=-np.log10(k.q))
mods = nx.community.greedy_modularity_communities(g, weight="weight")
out = []
for j, group in enumerate(mods):
    g0 = g.subgraph(group)
    for k in sorted(group):
        lineage, program = k.split("_")
        out.append(
            dict(
                module=f"MCP{j + 1:02d}",
                node=k,
                lineage=lineage,
                program=program,
                n=len(group),
                links=g0.number_of_edges(),
                degree=g0.degree(k),
                strength=g0.degree(k, weight="weight"),
            )
        )
put(pd.DataFrame(out), "communities")
from functools import reduce

t = reduce(
    lambda x, y: x.merge(y, on="edge", how="outer"),
    [
        df(k)[["edge", "median", "pval", "sign", "q"]]
        .set_index("edge")
        .add_suffix("_" + j)
        .reset_index()
        for k, j in zip(["cross_network", "source_cross", "disease_cross"], ["base", "src", "dx"])
    ],
)
t["max_q"] = t[["q_base", "q_dx", "q_src"]].max(axis=1, skipna=False)
t["stable"] = (t.max_q < 0.05) & (t.sign_base == t.sign_dx) & (t.sign_base == t.sign_src)
put(t, "network_votes")
