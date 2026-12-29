from helpers import *


def combine(dat, keys, level):
    # For direction, Bonferroni-min within disease or source and arbitrary-dependence partial conjunction across them.
    x = dat.copy()
    for sign in [1, -1]:
        x[str(sign)] = np.where(x.beta * sign > 0, x.pval * 0.5, 1 - x.pval * 0.5)
    t = (
        x.groupby(keys + [level])
        .agg(n=("pval", "size"), up=("1", "min"), down=("-1", "min"))
        .reset_index()
    )
    for k in ["up", "down"]:
        t[k] = (t[k] * t.n).clip(upper=1.0)
    l = []
    for cat, z in t.groupby(keys):
        n = len(z)
        if n < 2:
            continue
        u, v = np.sort(z.up), np.sort(z.down)
        l.append([*cat, n, min(1, u[1] * (n - 1)), min(1, v[1] * (n - 1))])
    return pd.DataFrame(l, columns=keys + [level + "_n", level + "_up", level + "_down"])


def go(y, keys):
    t = combine(y, keys, "dx").merge(combine(y, keys, "block"), on=keys)
    t["up"] = t[["dx_up", "block_up"]].max(axis=1)
    t["down"] = t[["dx_down", "block_down"]].max(axis=1)
    t["pval"] = (t[["up", "down"]].min(axis=1) * 2).clip(upper=1)
    t["direction"] = np.where(t.up <= t.down, "higher", "lower")
    t["q"] = bh(t.pval)
    return t.sort_values("q")


if __name__ == "__main__":
    y = read("family_effects.tsv.gz")
    for split in ["disease", "source", "fixed"]:
        u = y.query('split==@split and cluster!="Total"').copy()
        t = go(u, ["program", "cluster"])
        print(split, len(t))
        print(t.query("q<0.05")[["program", "cluster", "direction", "pval", "q"]].head(20))
        put(t, "pc_" + split)
    a = read("coupled.tsv").rename(columns={"r": "beta"})
    print(go(a, ["pair"]))
