"""Reproject each donor cohort without gene voting from its source or diagnosis."""

import network as nw
from validation import *


def held(task):
    mode, p, key, dx = task
    sets = {
        r.program: r.genes.split("|")
        for r in ref[(ref.split == mode) & (ref.excluded == key)].itertuples()
    }
    out = nw.run(p, sets, dx)
    if not out:
        return {}
    return pd.concat(out)


if __name__ == "__main__":
    os.chdir(here9)
    nw.data = ss.data()
    ref = read("fold_genes.tsv")
    plans = df("all_network")
    for mode in ["disease", "source"]:
        if mode == "disease":
            key = [(mode, p, d, d) for p, d in plans[["p", "dx"]].drop_duplicates().values]
        else:
            key = [(mode, p, b, None) for p, b in plans[["p", "block"]].drop_duplicates().values]
        with ss.get_context("fork").Pool(4) as pool:
            results = pool.map(held, key)
        x = (
            pd.concat([u for u in results if len(u)])
            .dropna(subset=["pval"])
            .sort_values(["n", "p", "dx"], ascending=[False, True, True])
            .drop_duplicates(["edge", "block"])
        )
        x["qval"] = bh(x.pval)
        x["q_d"] = bh(x.p_d)
        put(x, mode + "_network")
        disease(x, mode + "_cross")
        z = df(mode + "_cross")
        u = z.query("q<.05")
        print(mode, len(z), len(u), len(set(u.edge) & set(df("cross_network").query("q<.05").edge)))
        print(u.edge.tolist())
