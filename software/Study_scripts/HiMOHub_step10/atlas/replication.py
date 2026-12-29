"""Summarize leave-diagnosis-out comparisons. Shared blocks count once per direction."""

from lib import df, write

u = df("family_effects.tsv.gz").query('split=="disease" and cluster!="Total"').copy()
key = ["program", "cluster", "dx"]
z = u[u.groupby(key).block.transform("nunique") >= 2].copy()
t = z.groupby(key + ["block"], as_index=False).agg(beta=("beta", "mean"), q=("q", "min"))
# beta is descriptive only. The smallest q is from the original models, not a test of mean beta.
write(t, "out_of_group.tsv")
z["up"] = z.block.where((z.beta > 0) & (z.q < 0.05))
z["down"] = z.block.where((z.beta < 0) & (z.q < 0.05))
a = z.groupby(key, as_index=False).agg(
    blocks=("block", "nunique"),
    up=("up", "nunique"),
    down=("down", "nunique"),
    comparisons=("block", "size"),
)
write(a, "out_of_group_counts.tsv")
print(
    "eligible, at least one, two blocks same direction",
    len(a),
    len(a.query("up>0 or down>0")),
    len(a.query("up>=2 or down>=2")),
)
