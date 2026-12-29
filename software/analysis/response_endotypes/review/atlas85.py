"""Align three existing, non-independent tests by the original program dictionary."""

from himofig import *
from matplotlib.patches import Rectangle
from matplotlib.colors import LinearSegmentedColormap

w = Path(__file__).resolve().parents[1]
old = w.parent / "cellular_landscape/landscape"
v = pd.read_table(old / "catalog.tsv")
r = pd.read_table(old / "recurrence.tsv")
m = pd.read_table(w / "modules28/public/Module28_screen.tsv")
g = pd.read_table(w / "endotypes28/public/Gradient28_tree.tsv")
assert r.shape[0] == 3034
d = v[["name", "short", "representatives", "genes", "signature", "bulk_pan_q"]].rename(
    columns={"short": "program", "bulk_pan_q": "tissue_q"}
)
d = d.merge(
    g[["program", "signature", "decision", "branch"]], on=["program", "signature"], validate="1:1"
)
d = d.merge(
    r.groupby("name", as_index=False).q.min().rename(columns={"q": "cell_min_q"}),
    how="left",
    on="name",
)
assert r.query("q<.05").direction.eq("higher").all()
for tag, fold in [("discovery", "Discovery"), ("test", "Validation")]:
    t = (
        m[m.partition == fold]
        .set_index("code")[["sources", "n", "mean_r", "q"]]
        .add_prefix(tag + "_")
    )
    d = d.join(t, on="signature")
s = d.tissue_q.lt(0.05)
b = d.cell_min_q.lt(0.05)
c = d.test_q.lt(0.05) & d.test_mean_r.gt(0) & d.discovery_q.lt(0.05) & d.discovery_mean_r.gt(0)
d["support"] = s.astype(int) + b.astype(int) + c.astype(int)
assert (
    d.tissue_q.count(),
    d.cell_min_q.count(),
    d.test_q.count(),
    s.sum(),
    b.sum(),
    c.sum(),
    (s & c).sum(),
    (s & b & c).sum(),
) == (77, 37, 53, 11, 4, 15, 5, 2)
assert len(d) == 85 and d.genes.str.split("|").str.len().sum() == 1370
d["coordination"] = np.where(
    d.test_q.isna(), "Not tested", np.where(c, "Replicated", "No replication")
)
d = d.sort_values(
    ["support", "tissue_q", "cell_min_q", "test_q", "program"],
    ascending=[False, True, True, True, True],
).reset_index(drop=True)
d.rename(columns={"name": "program_name"}, inplace=True)
d.to_csv(w / "modules28/public/Module28_atlas.tsv", index=False, sep="\t", float_format="%.11g")
print(
    d.loc[d.support >= 2, ["program", "support", "tissue_q", "cell_min_q", "test_q"]].to_string(
        index=False
    )
)
p = Page("S90", 236)
for i in range(2):
    a = p.panel(
        "AB"[i],
        (91.5 * i, 0, 91.5, 236),
        ["Tissue and cellular evidence", "Tissue and cellular evidence"][i],
        (1, 8, 1, 1),
    )
    a.set(xlim=(0, 89.5), ylim=(227, 0))
    a.axis("off")
    col = [RED, PURPLE, TEAL][i]
    for x, head in [(0, "Program"), (36, "Gene")]:
        a.text(x, 12, head, va="center", weight="bold")
    for x, head in zip([62, 72, 82], ["Tissue", "Cells", "Coord."]):
        a.text(x, 11, head, va="center", ha="center", rotation=50)
    for j, row in enumerate(d.iloc[43 * i : 43 * (i + 1)].itertuples()):
        y = 21 + 4.51 * j
        if j % 2 == 0:
            a.add_patch(Rectangle((0, y - 2.2), 88.8, 4.4, facecolor="#f1f5f8", edgecolor="none"))
        a.text(0.2, y, row.program, va="center", weight="bold" if row.support == 3 else "normal")
        a.text(36, y, row.representatives.split("|")[0], va="center")
        for x, q, c0 in zip(
            [62, 72, 82], [row.tissue_q, row.cell_min_q, row.test_q], [RED, PURPLE, TEAL]
        ):
            if pd.isna(q):
                a.plot([x - 1.2, x + 1.2], [y, y], lw=0.6, color="k")
            else:
                a.scatter(
                    x,
                    y,
                    s=40,
                    marker="o",
                    fc=c0 if q < 0.05 else "white",
                    ec=c0 if q < 0.05 else "#415978",
                    lw=0.7,
                )
    if not i:
        for x, t, c0 in zip([2, 32, 60], ["Tissue", "Cells", "Coordination"], [RED, PURPLE, TEAL]):
            a.scatter(x, 220, s=40, c=c0)
            a.text(x + 3, 220, t, va="center")
    else:
        for j, (x, s) in enumerate([(2, "q < 0.05"), (30, "q ≥ 0.05"), (59, "Not tested")]):
            if j == 2:
                a.plot([x - 1.2, x + 1.2], [220, 220], lw=0.6, c="k")
            else:
                a.scatter(x, 220, s=40, fc="k" if not j else "white", ec="k", lw=0.7)
            a.text(x + 3, 220, s, va="center")
p.save()
